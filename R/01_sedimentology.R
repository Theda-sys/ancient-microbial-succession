# =============================================================================
# FIGURE 1 — CONSOLIDATED & CORRECTED SCRIPT
# Sedimentary metagenomes: beta diversity, depth succession
# BH threshold: 0.10 throughout unless stated.
# Screening only; no authentication in Figure 1 sections.
# =============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(stringr)
  library(tibble)
  library(readr)
  library(purrr)
  library(ggplot2)
  library(vegan)
  library(indicspecies)
  library(scales)
  library(ggrepel)
  library(ggtext)
  library(patchwork)
})

# =============================================================================
# 0. ALL PATHS — edit this block only
# =============================================================================
base_dir <- normalizePath("~/Documents/UiO/Stickelbacks", mustWork = TRUE)
out_fig  <- "/Users/tubartol/Documents/UiO/Stickelbacks/manuscript_final/figures" 
out_tab  <- "/Users/tubartol/Documents/UiO/Stickelbacks/manuscript_final/tabels"
out_rds  <- "/Users/tubartol/Documents/UiO/Stickelbacks/manuscript_final/dataframes"

# ---- Input files ----
f_clean_long <- file.path(out_rds, "prok_genus_ECO_STRICT_long.rds")   # 158 genera, 37 samples
f_meta       <- file.path(out_rds, "meta_ord37_clean.csv")

# =============================================================================
# 1. Shared aesthetics, theme, and helpers
# =============================================================================
env_order <- c("Marine", "Transient", "Freshwater")

cols_env  <- c(Marine = "#CD5C5C", Transient = "#71797E", Freshwater = "#4682B4")
cols_site <- c(J1 = "#E69F00", J3 = "#009E73", J4 = "#CC79A7")

auth_cols <- c(
  "High (>=10%)"     = "#B2182B",
  "Moderate (5-10%)" = "#F4A582",
  "Low (<5%)"        = "#AAAAAA"
)

theme_fig1 <- theme_bw(base_size = 12) +
  theme(
    panel.grid       = element_blank(),
    axis.text        = element_text(size = 12),
    strip.background = element_rect(fill = "grey92", colour = NA),
    strip.text       = element_text(size = 12, face = "bold"),
    legend.text      = element_text(size = 10),
    legend.title     = element_text(size = 12, face = "bold")
  )

save_panel <- function(plot, name, w, h) {
  ggsave(file.path(out_fig, paste0(name, ".svg")),
         plot, width = w, height = h, device = "svg")
  ggsave(file.path(out_fig, paste0(name, ".png")),
         plot, width = w, height = h, device = "png", dpi = 300)
  message("Saved: ", name)
}

need_cols <- function(df, cols, label = deparse(substitute(df))) {
  miss <- setdiff(cols, names(df))
  if (length(miss) > 0)
    stop(label, " is missing columns: ", paste(miss, collapse = ", "))
  invisible(TRUE)
}

stouffer_combine <- function(p_vec, rho_vec) {
  p_floor <- pmax(p_vec, 1e-10)
  z <- sum(qnorm(1 - p_floor / 2) * sign(rho_vec),
           na.rm = TRUE) / sqrt(sum(!is.na(p_vec)))
  list(z = z, p = 2 * pnorm(-abs(z)))
}

# =============================================================================
# 2. Load data and build matrices
# =============================================================================
# ---- 2a. Metadata ----
meta_raw <- read.csv("/Users/tubartol/Documents/UiO/Stickelbacks/Manuscript/dataframes/meta_ord37_clean.csv", check.names = FALSE)

need_cols(meta_raw, c("sample", "EnvironmentCombined",
                      "Site_clean", "depth_mid_cm"))

# ---- 2b. Clean genus long table ----
prok_clean <- readRDS("/Users/tubartol/Documents/UiO/Stickelbacks/Manuscript/dataframes/prok_genus_ECO_STRICT_long.rds")

need_cols(prok_clean, c(
  "sample",
  "taxon",
  "reads",
  "relAb_use_renorm",
  "EnvironmentCombined",
  "Site_clean",
  "depth_mid_cm"
))

# Audit on load — print what you have
cat("=== prok_genus_CLEAN_long audit ===\n")
cat("Samples :", n_distinct(prok_clean$sample), "\n")
cat("Genera  :", n_distinct(prok_clean$taxon),  "\n")
cat("relAb_clean range:",
    round(range(prok_clean$relAb_use_renorm, na.rm = TRUE), 6), "\n")
# relAb_clean range: 6e-06 0.40242 

# Confirm per-sample relAb sums to 1
relAb_check <- prok_clean %>%
  group_by(sample) %>%
  summarise(s = sum(relAb_use_renorm, na.rm = TRUE), .groups = "drop")
stopifnot(all(abs(relAb_check$s - 1) < 1e-6))
cat("relAb_clean sums to 1 for all samples: OK\n\n")

# ---- 2c. Build meta_ord (analysis metadata) ----
# Join metadata from prok_clean (already carries env/site/depth)
# Use meta_raw as authoritative source for any extra columns
meta_ord <- prok_clean %>%
  distinct(sample, Site_clean, EnvironmentCombined, depth_mid_cm,
           bottom_cm, top_cm) %>%
  left_join(
    meta_raw %>% select(sample, Age_kyrBP_est) %>% distinct(),
    by = "sample"
  ) %>%
  filter(
    EnvironmentCombined %in% env_order,
    !is.na(depth_mid_cm)
  ) %>%
  mutate(
    EnvironmentCombined = factor(EnvironmentCombined, levels = env_order),
    Site_clean          = factor(Site_clean, levels = c("J1", "J3", "J4"))
  ) %>%
  distinct(sample, .keep_all = TRUE) %>%
  arrange(Site_clean, depth_mid_cm)

cat("=== meta_ord ===\n")
cat("n samples:", nrow(meta_ord), "\n")
meta_ord %>% count(EnvironmentCombined) %>% print()
meta_ord %>% count(Site_clean)          %>% print()

# ---- 2d. Within-site normalised depth ----
meta_ord <- meta_ord %>%
  group_by(Site_clean) %>%
  mutate(
    depth_min_site = min(depth_mid_cm, na.rm = TRUE),
    depth_max_site = max(depth_mid_cm, na.rm = TRUE),
    depth_norm     = (depth_mid_cm - depth_min_site) /
      (depth_max_site - depth_min_site)
    # 0 = shallowest (most recent) within site
    # 1 = deepest (oldest) within site
  ) %>%
  ungroup()

# Diagnostic: every site should span 0–1
meta_ord %>%
  group_by(Site_clean) %>%
  summarise(
    n        = n(),
    raw_min  = round(min(depth_mid_cm), 1),
    raw_max  = round(max(depth_mid_cm), 1),
    norm_min = round(min(depth_norm), 3),
    norm_max = round(max(depth_norm), 3),
    .groups  = "drop"
  ) %>%
  print()

write_csv2(
  meta_ord,
  file = file.path(out_tab, "meta_ord.csv")
)

# ---- 2e. Wide count matrix ----
# For dbRDA you reconstruct X_counts from reads, not from relAb_use_renorm, then compute row‑wise library sizes and build,
# X_rel by dividing by libsize (relative abundances),
# D_bc from X_rel with Bray–Curtis.
# This is standard: distance is based on relative abundances (BC on X_rel), but using the raw counts as the starting point avoids rounding issues and preserves integer structure for potential alternative transforms.

X_counts <- prok_clean %>%
  filter(sample %in% meta_ord$sample) %>%
  select(sample, taxon, reads) %>%
  group_by(sample, taxon) %>%
  summarise(reads = sum(reads, na.rm = TRUE), .groups = "drop") %>%
  pivot_wider(names_from  = taxon,
              values_from = reads,
              values_fill = 0) %>%
  as.data.frame()

rownames(X_counts) <- X_counts$sample
X_counts$sample    <- NULL
X_counts           <- as.matrix(X_counts)

# Align rows to meta_ord order — CRITICAL for vegan
X_counts  <- X_counts[meta_ord$sample, , drop = FALSE]
stopifnot(identical(rownames(X_counts), meta_ord$sample))

saveRDS(
  X_counts,
  file = file.path(out_rds, "prok_genus_x_counts.rds")
)

# ---- 2f. Check library sizes ----
libsize <- rowSums(X_counts)
libsize_df <- tibble(
  sample              = names(libsize),
  total_prok_reads    = libsize,
  EnvironmentCombined = meta_ord$EnvironmentCombined,
  Site_clean          = meta_ord$Site_clean
) %>% arrange(total_prok_reads)

cat("\n=== Library size summary (after contamination removal) ===\n")
print(summary(libsize))
cat("\nLowest 5 samples:\n")
print(head(libsize_df, 5))

if (any(libsize == 0))    stop("Zero-read samples detected — check exclusions.")
if (any(libsize < 10000)) warning("Some samples have <10k reads after contamination removal.")

# ---- 2g. Transformations ----
X_rel <- sweep(X_counts, 1, libsize, "/")          # relative abundance
X_hel <- decostand(X_counts, method = "hellinger") # hellinger
X_pa  <- (X_counts > 0) * 1L                       # presence/absence

cat("\n=== Matrix dimensions ===\n")
cat("X_counts:", nrow(X_counts), "samples ×", ncol(X_counts), "genera\n")
cat("X_rel   :", nrow(X_rel),    "samples ×", ncol(X_rel),    "genera\n")

# ---- 2h. Distance matrix for ordination ----
# Uses only samples with depth info (all 37 should have it)
meta_mod <- meta_ord %>% filter(!is.na(depth_mid_cm))

D_bc <- vegdist(X_rel[meta_mod$sample, , drop = FALSE],
                method = "bray")
stopifnot(identical(labels(D_bc), meta_mod$sample))

cat("\n=== Distance matrix ===\n")
cat("D_bc: n =", attr(D_bc, "Size"), "samples\n")
cat("Range:", round(range(D_bc), 3), "\n\n")

# Distance range 0.078–0.597 is reasonable 


# =============================================================================
# COMMUNITY (full genus screening set, 37 × 158) — Supplementary Tables
# Mirrors the genus-auth PART 23 (S6/S10) and MAG (S15) pipelines EXACTLY.
#
# DESIGN DECISIONS (locked, identical to S10 / S15):
#   - Distance: Bray–Curtis on RELATIVE ABUNDANCE (X_rel) everywhere.
#       * dbRDA: capscale(D_bc ~ ..., sqrt.dist = TRUE)
#       * Mantel + centroid: same bc_full
#   - PERMANOVA: by = "margin" (Type III)  <-- CHANGED from your by="terms"
#   - p-values: BOTH conventions reported (two-sided / one-sided +1)
#   - Permutation: explicit within-site loop (not ave()), set.seed(42)
#
# Inputs expected (from your Section 2):
#   X_rel      : matrix, 37 samples × 158 genera, relative abundance (rows sum ~1)
#   meta_mod   : data.frame aligned to rownames(X_rel); cols sample,
#                EnvironmentCombined (factor), Site_clean (factor), depth_mid_cm
#   env_order  : c("Marine","Transient","Freshwater")
#   out_tab    : output directory
# =============================================================================

stopifnot(exists("X_rel"), exists("meta_mod"), exists("env_order"))
set.seed(42)

# Align + full BC matrix
stopifnot(identical(rownames(X_rel), meta_mod$sample))
bc_full <- as.matrix(vegdist(X_rel, method = "bray"))
cat(sprintf("Community matrix: %d samples × %d genera (rel. abundance, BC)\n",
            nrow(X_rel), ncol(X_rel)))

perm_pvals <- function(perm_r, obs_r) {
  c(p_two_sided = mean(abs(perm_r) >= abs(obs_r)),
    p_one_sided = (sum(perm_r >= obs_r) + 1) / (length(perm_r) + 1))
}

# =============================================================================
# (a) Partial dbRDA (all samples): BC ~ Environment + depth | Site
# =============================================================================
D_bc <- vegdist(X_rel, method = "bray")
stopifnot(identical(labels(D_bc), meta_mod$sample))

set.seed(42)
cap_p       <- capscale(D_bc ~ EnvironmentCombined + depth_mid_cm + Condition(Site_clean),
                        data = meta_mod, sqrt.dist = TRUE)
cap_overall <- anova(cap_p, permutations = 9999)
cap_terms   <- anova(cap_p, by = "terms", permutations = 9999)
cap_axis    <- anova(cap_p, by = "axis",  permutations = 9999)

r2_env   <- cap_terms["EnvironmentCombined", "SumOfSqs"] / cap_p$tot.chi
r2_depth <- cap_terms["depth_mid_cm",        "SumOfSqs"] / cap_p$tot.chi

cat("\n== (a) Community partial dbRDA (BC, sqrt.dist) ==\n"); print(cap_terms)
cat(sprintf("Environment R2: %.3f (%.1f%%)\nDepth       R2: %.3f (%.1f%%)\n",
            r2_env, r2_env*100, r2_depth, r2_depth*100))

write_csv(as.data.frame(cap_overall) %>% rownames_to_column("term"),
          file.path(out_tab, "comm_a_dbRDA_overall.csv"))
write_csv(as.data.frame(cap_terms)   %>% rownames_to_column("term"),
          file.path(out_tab, "comm_a_dbRDA_terms.csv"))
write_csv(as.data.frame(cap_axis)    %>% rownames_to_column("axis"),
          file.path(out_tab, "comm_a_dbRDA_axis.csv"))

# =============================================================================
# (b) PERMANOVA within Transient (depth + Site, by = "margin")  <-- CHANGED
# =============================================================================
trans_meta <- meta_mod %>% filter(EnvironmentCombined == "Transient")

set.seed(42)
perm_trans <- adonis2(
  vegdist(X_rel[trans_meta$sample, , drop = FALSE], method = "bray") ~
    depth_mid_cm + Site_clean,
  data = trans_meta, permutations = 9999, by = "margin"
)
cat("\n== (b) Community PERMANOVA (Transient, by = margin) ==\n"); print(perm_trans)
cat(sprintf("R2(depth)=%.3f p=%.4f | R2(site)=%.3f p=%.4f\n",
            perm_trans["depth_mid_cm","R2"], perm_trans["depth_mid_cm","Pr(>F)"],
            perm_trans["Site_clean","R2"],   perm_trans["Site_clean","Pr(>F)"]))
write_csv(as.data.frame(perm_trans) %>% rownames_to_column("term"),
          file.path(out_tab, "comm_b_PERMANOVA_Transient.csv"))

# =============================================================================
# (c) Within-site stratified Mantel (explicit within-site loop)
# =============================================================================
sites_vec <- unique(trans_meta$Site_clean)

within_site_pairs <- do.call(rbind, lapply(sites_vec, function(s) {
  samp_s <- trans_meta$sample[trans_meta$Site_clean == s]
  if (length(samp_s) < 2) return(NULL)
  idx <- combn(seq_along(samp_s), 2)
  s1  <- samp_s[idx[1, ]]; s2 <- samp_s[idx[2, ]]
  data.frame(
    site       = as.character(s), s1 = s1, s2 = s2,
    bc_dist    = mapply(function(a, b) bc_full[a, b], s1, s2),
    depth_dist = abs(trans_meta$depth_mid_cm[match(s1, trans_meta$sample)] -
                       trans_meta$depth_mid_cm[match(s2, trans_meta$sample)]),
    stringsAsFactors = FALSE
  )
}))
cat(sprintf("\n== (c) within-site pairs: %d ==\n", nrow(within_site_pairs)))
print(within_site_pairs %>% count(site))

obs_r <- cor(within_site_pairs$depth_dist, within_site_pairs$bc_dist, method = "spearman")

set.seed(42)
n_perm <- 9999
perm_r <- numeric(n_perm)
for (i in seq_len(n_perm)) {
  shuf <- within_site_pairs$depth_dist
  for (s in unique(within_site_pairs$site)) {
    idx_s       <- which(within_site_pairs$site == s)
    shuf[idx_s] <- sample(shuf[idx_s])
  }
  perm_r[i] <- cor(shuf, within_site_pairs$bc_dist, method = "spearman")
}
pv <- perm_pvals(perm_r, obs_r)
cat(sprintf("Observed Spearman r: %.4f\n  p (two-sided)= %.4f\n  p (one-sided +1)= %.4f\n",
            obs_r, pv["p_two_sided"], pv["p_one_sided"]))

write_csv(
  tibble(test = "within_site_stratified_mantel_COMM",
         r = obs_r, p_two_sided = pv["p_two_sided"], p_one_sided = pv["p_one_sided"],
         permutations = n_perm, n_pairs = nrow(within_site_pairs),
         note = "depth permuted within site blocks; BC on X_rel; full 158-genus screening set"),
  file.path(out_tab, "comm_c_Mantel_withinSite_stratified.csv")
)

# =============================================================================
# (d) Per-site Spearman (depth-dist vs BC-dist)
# =============================================================================
site_cors <- within_site_pairs %>%
  group_by(site) %>%
  summarise(
    n_pairs    = n(),
    r_spearman = cor(depth_dist, bc_dist, method = "spearman"),
    p_value    = tryCatch(cor.test(depth_dist, bc_dist, method = "spearman",
                                   exact = FALSE)$p.value, error = function(e) NA_real_),
    .groups = "drop"
  )
cat("\n== (d) per-site Spearman ==\n"); print(as.data.frame(site_cors), digits = 3)
write_csv(site_cors, file.path(out_tab, "comm_d_Mantel_withinSite_perSite.csv"))

# =============================================================================
# (e) Centroid succession: within-site mean BC to Marine / Freshwater refs
# =============================================================================
get_refs <- function(env_label, site_val) {
  meta_mod$sample[meta_mod$EnvironmentCombined == env_label &
                    meta_mod$Site_clean == site_val]
}

dist_corrected <- lapply(seq_len(nrow(trans_meta)), function(i) {
  s    <- trans_meta$sample[i]; site <- as.character(trans_meta$Site_clean[i])
  rm <- get_refs("Marine", site);     d_mar <- if (length(rm)) mean(bc_full[s, rm]) else NA_real_
  rf <- get_refs("Freshwater", site); d_fw  <- if (length(rf)) mean(bc_full[s, rf]) else NA_real_
  mar_frac <- if (!is.na(d_mar) && !is.na(d_fw)) (1 - d_mar) / ((1 - d_mar) + (1 - d_fw)) else NA_real_
  data.frame(sample = s, Site_clean = site, depth_mid_cm = trans_meta$depth_mid_cm[i],
             mean_bc_marine = round(d_mar,3), mean_bc_fresh = round(d_fw,3),
             marine_fraction = round(mar_frac,3), has_marine_ref = !is.na(d_mar))
}) %>% bind_rows()

corrected_site_cor <- dist_corrected %>%
  filter(has_marine_ref) %>%
  group_by(Site_clean) %>%
  summarise(
    n            = n(),
    rho_mar_frac = suppressWarnings(cor(marine_fraction, depth_mid_cm, method="spearman", use="complete.obs")),
    p_mar_frac   = suppressWarnings(cor.test(marine_fraction, depth_mid_cm, method="spearman", exact=FALSE)$p.value),
    rho_fresh    = suppressWarnings(cor(mean_bc_fresh, depth_mid_cm, method="spearman", use="complete.obs")),
    p_fresh      = suppressWarnings(cor.test(mean_bc_fresh, depth_mid_cm, method="spearman", exact=FALSE)$p.value),
    .groups = "drop"
  )
cat("\n== (e) centroid succession (within-site) ==\n"); print(as.data.frame(corrected_site_cor))

j1_df <- dist_corrected %>% filter(Site_clean == "J1")
ct_j1 <- if (nrow(j1_df) >= 3)
  suppressWarnings(cor.test(j1_df$mean_bc_fresh, j1_df$depth_mid_cm,
                            method = "spearman", exact = FALSE)) else NULL
if (!is.null(ct_j1))
  cat(sprintf("J1 FW dist vs depth: rho=%.3f, p=%.4f (n=%d)\n",
              ct_j1$estimate, ct_j1$p.value, nrow(j1_df)))

write_csv(dist_corrected,     file.path(out_tab, "comm_e_DistToCentroids.csv"))
write_csv(corrected_site_cor, file.path(out_tab, "comm_e_CentroidCorrelation_withinSite.csv"))

cat("\nCommunity S-tables (a–e) complete. Written to out_tab.\n")

# =============================================================================
# (f) — Figure: within-site Mantel scatter (FULL community, 158 genera)
# Mirrors the KO Fig5B block exactly. Distance = Bray-Curtis on X_rel
# (relative abundance, full unauthenticated screening set).
# =============================================================================
suppressPackageStartupMessages({ library(ggplot2); library(dplyr) })

core_cols <- c(J1 = "#E69F00", J3 = "#009E73", J4 = "#CC79A7")  # must match all other panels

core_lab_comm <- site_cors %>%
  mutate(lab = sprintf("%s: r=%.2f, p=%.3f (n=%d)", site, r_spearman, p_value, n_pairs)) %>%
  arrange(site)

pooled_lab_comm <- sprintf("Pooled within-site Mantel\nr = %.3f, p = %.4f / %.4f (n=%d pairs, 9999 perms)",
                           obs_r, pv["p_two_sided"], pv["p_one_sided"],
                           nrow(within_site_pairs))

fig_comm <- ggplot(within_site_pairs,
                   aes(depth_dist, bc_dist, colour = site, fill = site)) +
  geom_point(aes(shape = site), size = 2, alpha = 0.7, stroke = 0.3, colour = "grey30") +
  geom_smooth(method = "lm", se = TRUE, linewidth = 0.8, alpha = 0.15) +
  scale_colour_manual(values = core_cols, name = "core") +
  scale_fill_manual(values = core_cols, name = "core") +
  labs(x = "Depth distance within site (cm)",
       y = "Bray\u2013Curtis dissimilarity") +   # relative-abundance BC, full genus set
  annotate("text", x = Inf, y = Inf, hjust = 1.02, vjust = seq(1.4, 4.0, length.out = 3),
           label = core_lab_comm$lab, colour = core_cols[core_lab_comm$site],
           size = 3, fontface = "italic") +
  annotate("label", x = -Inf, y = -Inf, hjust = -0.02, vjust = -0.3,
           label = pooled_lab_comm, size = 2.9, label.size = 0.3,
           fill = "white", colour = "black") +
  scale_shape_manual(values = c(J1 = 21, J3 = 24, J4 = 22)) +
  theme_bw(base_size = 12) +
  theme(panel.grid.minor = element_blank(),
        axis.text = element_text(size = 12),
        axis.title = element_text(size = 12),
        panel.border = element_rect(colour = "grey70", linewidth = 0.4),
        legend.position = "right")

ggsave(file.path(out_tab, "../2551_Figures/community/FigureS_comm_mantel_relabund.svg"),
       fig_comm, width = 4.5, height = 3)
print(fig_comm)

cat("\nCommunity Mantel figure (full 158-genus set) complete.\n")

# =============================================================================
# 3. Partial dbRDA (Bray-Curtis ~ Environment + depth | Site)
# =============================================================================
site_sc <- cap_p$CCA$wa
colnames(site_sc)[1:min(2, ncol(site_sc))] <- c("CAP1", "CAP2")[1:min(2, ncol(site_sc))]
scr <- as.data.frame(site_sc[, 1:2, drop = FALSE]) %>%
  rownames_to_column("sample") %>%
  left_join(meta_mod, by = "sample")

pct1      <- cap_p$CCA$eig[1] / sum(cap_p$CCA$eig) * 100
pct2      <- if (length(cap_p$CCA$eig) >= 2) cap_p$CCA$eig[2] / sum(cap_p$CCA$eig) * 100 else 0
p_overall <- cap_overall$`Pr(>F)`[1]

cent_env <- scr %>%
  group_by(EnvironmentCombined) %>%
  summarise(CAP1 = mean(CAP1), CAP2 = mean(CAP2), .groups = "drop")

# ---- Term-level PERMANOVA for caption/text ----------------------------------
cat("\n=== PERMANOVA by term ===\n")
print(cap_terms)

cat("\n=== Variance partitioning ===\n")
# Proportion of total constrained variance explained by each term
r2_env   <- cap_terms["EnvironmentCombined", "SumOfSqs"] /
  cap_p$tot.chi
r2_depth <- cap_terms["depth_mid_cm", "SumOfSqs"] /
  cap_p$tot.chi

cat(sprintf("Environment R²: %.3f (%.1f%%)\n",
            r2_env,   r2_env   * 100))
cat(sprintf("Depth       R²: %.3f (%.1f%%)\n",
            r2_depth, r2_depth * 100))

# Depth       R²: 0.098 (9.8%)
# Environment R²: 0.137 (13.7%)

# =============================================================================
# Panel A — REVISED: Environmental transition arrow + depth_norm colour
# Remove: per-site trajectory paths (confusing)
# Add:    centroid-to-centroid arrows Marine → Transient → Freshwater
# Keep:   depth_norm fill on points (within-site gradient)
# =============================================================================

# ---- Diagnostic: print trajectory order per site ----
# Build depth-ordered trajectories per site
scr_traj <- scr %>%
  arrange(Site_clean, depth_mid_cm) %>%
  group_by(Site_clean) %>%
  mutate(traj_order = row_number()) %>%
  ungroup()

# Diagnostic (what you already do)
scr_traj %>%
  select(Site_clean, traj_order, depth_mid_cm, depth_norm,
         EnvironmentCombined, CAP1, CAP2) %>%
  arrange(Site_clean, traj_order) %>%
  print(n = 40)

scr_traj_out <- scr_traj %>%
  arrange(Site_clean, traj_order) %>%
  mutate(
    depth_mid_cm = round(depth_mid_cm, 1),
    depth_norm   = round(depth_norm, 3),
    CAP1         = round(CAP1, 3),
    CAP2         = round(CAP2, 3)
  ) %>%
  select(Site_clean, traj_order, sample,
         EnvironmentCombined, depth_mid_cm, depth_norm,
         CAP1, CAP2)

readr::write_tsv(
  scr_traj_out,
  file.path(out_tab, "Table_traj_dbRDA_depth_order.tsv")
)

# =============================================================================
# Shared depth gradient — define ONCE, reuse in all figures
# =============================================================================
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

# =============================================================================
# Panel A — Environmental transition arrow + depth_norm colour
# =============================================================================

# ---- Centroids ----
cent_env <- scr %>%
  mutate(EnvironmentCombined = factor(EnvironmentCombined, levels = env_order)) %>%
  group_by(EnvironmentCombined) %>%
  summarise(
    CAP1 = mean(CAP1),
    CAP2 = mean(CAP2),
    n    = n(),
    .groups = "drop"
  ) %>%
  arrange(match(EnvironmentCombined, env_order))

# ---- Centroid segments for arrows ----
cent_arrows <- cent_env %>%
  mutate(CAP1_end = lead(CAP1), CAP2_end = lead(CAP2)) %>%
  filter(!is.na(CAP1_end))

# ---- Attach depth_norm to scr (join from meta_depth_norm if not present) ---
# depth_norm: 0 = shallowest (recent), 1 = deepest (ancient)
# Non-Transient samples will have NA → rendered as grey70 via na.value
if (!"depth_norm" %in% names(scr)) {
  scr <- scr %>%
    left_join(
      meta_depth_norm %>% select(sample, depth_norm),
      by = "sample"
    )
}

# Drop pre-computed hex columns — no longer needed
scr <- scr %>% select(-any_of(c("pt_fill", "depth_norm_inv")))

# =============================================================================
pA <- ggplot(scr, aes(CAP1, CAP2)) +
  
  # ---- 1. Environment ellipses ----
stat_ellipse(
  aes(group  = EnvironmentCombined,
      colour = EnvironmentCombined),
  type      = "t", level = 0.95,
  linewidth = 0.7, linetype = "dashed",
  alpha     = 0.7, show.legend = FALSE
) +
  
  # ---- 2. Sample points: shape = site, fill = depth_norm gradient ----
geom_point(
  aes(shape = Site_clean,
      fill  = depth_norm),      # raw 0-1 value → scale handles colour
  size   = 2,
  colour = "grey15",
  stroke = 0.5
) +
  
  # ---- 3. Centroid markers ----
geom_point(
  data        = cent_env,
  aes(x = CAP1, y = CAP2, colour = EnvironmentCombined),
  inherit.aes = FALSE,
  shape = 3, size = 4, stroke = 2.2,
  show.legend = FALSE
) +
  
  # ---- 4. Transition arrows: halo + coloured ----
geom_segment(
  data        = cent_arrows,
  aes(x = CAP1, y = CAP2, xend = CAP1_end, yend = CAP2_end),
  inherit.aes = FALSE,
  colour    = "white", linewidth = 2.8, lineend = "round",
  arrow = arrow(length = unit(0.28, "cm"), type = "closed", ends = "last")
) +
  geom_segment(
    data        = cent_arrows,
    aes(x    = CAP1,     y    = CAP2,
        xend = CAP1_end, yend = CAP2_end,
        colour = EnvironmentCombined),
    inherit.aes = FALSE,
    linewidth = 1.4, lineend = "round",
    arrow = arrow(length = unit(0.22, "cm"), type = "closed", ends = "last")
  ) +
  
  # ---- 5. Centroid labels ----
ggrepel::geom_label_repel(
  data        = cent_env,
  aes(x      = CAP1,
      y      = CAP2,
      label  = paste0(EnvironmentCombined, "\n(n=", n, ")"),
      colour = EnvironmentCombined),
  inherit.aes   = FALSE,
  size          = 3.0,
  fontface      = "bold",
  fill          = alpha("white", 0.85),
  label.size    = 0.2,
  box.padding   = 0.6,
  label.padding = unit(0.15, "cm"),
  show.legend   = FALSE
) +
  
  # ---- Scales ----
scale_colour_manual(
  values = cols_env,
  name   = "Environment",
  guide  = guide_legend(
    override.aes = list(
      shape     = NA,
      linetype  = "dashed",
      linewidth = 0.8
    ),
    order = 2
  )
) +
  scale_shape_manual(
    values = c(J1 = 21, J3 = 24, J4 = 22),
    name   = "Site",
    guide  = guide_legend(
      override.aes = list(fill = "grey70", colour = "grey15", size = 2.5),
      order = 3
    )
  ) +
  depth_fill_scale() +    # replaces scale_fill_identity — produces legend
  
  labs(
    x = paste0("dbRDA1 (", round(pct1, 1), "%)"),
    y = paste0("dbRDA2 (", round(pct2, 1), "%)")
  ) +
  theme_fig1 +
  theme(axis.text = element_text(size = 12),
        axis.title = element_text(size = 12),
    legend.position  = "right",
    legend.box       = "vertical",
    legend.spacing.y = unit(0.2, "cm"),
    plot.caption     = element_text(size = 8, colour = "grey40")
  )

save_panel(pA, "Fig1A_dbRDA_env_transition", w = 4, h = 2.5)

# ---- Print centroid coordinates for methods --------------------------------
cat("\n=== Centroid positions in ordination space ===\n")
print(cent_env)

# ---- Diagnostic: depth-ordered trajectories per site ----------------------
sscr_traj_out <- scr %>%
  arrange(Site_clean, depth_mid_cm) %>%
  group_by(Site_clean) %>%
  mutate(traj_order = row_number()) %>%
  ungroup() %>%
  mutate(depth_mid_cm = round(depth_mid_cm, 1), depth_norm = round(depth_norm, 3),
         CAP1 = round(CAP1, 3), CAP2 = round(CAP2, 3)) %>%
  select(Site_clean, traj_order, sample, EnvironmentCombined, depth_mid_cm, depth_norm, CAP1, CAP2)

write_tsv(scr_traj_out, file.path(out_tab, "TableS_traj_dbRDA_depth_order.tsv"))
# =============================================================================
# 4. IndVal indicator taxa (ECO_STRICT, 37 x 158)
# =============================================================================
meta_sub <- meta_ord %>%
  filter(sample %in% rownames(X_counts)) %>%
  arrange(match(sample, rownames(X_counts)))
stopifnot(identical(meta_sub$sample, rownames(X_counts)))

set.seed(42)
iv_res <- multipatt(
  X_rel,
  cluster = factor(meta_sub$EnvironmentCombined, levels = env_order),
  func    = "IndVal.g",
  duleg   = TRUE,
  control = how(nperm = 999)
)

# ---- 4a. Tidy IndVal table with BH correction -------------------------------

# Base IndVal table from multipatt$sign, including raw p and stat
iv_tab <- as.data.frame(iv_res$sign) %>%
  tibble::rownames_to_column("taxon") %>%
  dplyr::rename(
    p_raw = p.value  # raw permutation p from multipatt
  ) %>%
  dplyr::mutate(
    p_adj = p.adjust(p_raw, method = "BH")
  )

# Add group-count and primary environment (based on s.Marine/s.Transient/s.Freshwater)
env_cols <- c("s.Marine", "s.Transient", "s.Freshwater")
env_map  <- c("Marine", "Transient", "Freshwater")
names(env_map) <- env_cols

iv_tab_full <- iv_tab %>%
  dplyr::mutate(
    n_groups = rowSums(dplyr::select(., dplyr::all_of(env_cols))),
    primary_env = apply(dplyr::select(., dplyr::all_of(env_cols)), 1, function(x) {
      if (all(is.na(x)) || sum(x) == 0) return(NA_character_)
      env_map[names(x)[which(x == 1)[1]]]
    })
  ) %>%
  dplyr::arrange(p_adj, dplyr::desc(stat))

# Save full table (all 158 genera)
iv_tab_out <- iv_tab_full %>%
  dplyr::mutate(
    stat  = round(stat, 3),
    p_raw = signif(p_raw, 3),
    p_adj = signif(p_adj, 3)
  )

readr::write_csv(iv_tab_out,
                 file.path(out_tab, "Table_IndVal_all_genera.csv"))

# ---- 4b. Significant indicators (q<0.10, stat>0.5) -------------------------

padjcut <- 0.10
statcut <- 0.50

iv_sig_full <- iv_tab_full %>%
  dplyr::filter(!is.na(p_adj),
                p_adj < padjcut,
                stat  > statcut) %>%
  dplyr::mutate(
    stat  = round(stat, 3),
    p_raw = signif(p_raw, 3),
    p_adj = signif(p_adj, 3)
  ) %>%
  dplyr::arrange(p_adj, dplyr::desc(stat))

cat("IndVal: ", nrow(iv_sig_full),
    "genera with p_adj<", padjcut, " and stat >", statcut, "\n")

readr::write_csv(iv_sig_full,
                 file.path(out_tab, "Table_IndVal_significant_genera.csv"))



# =============================================================================
# Fig 1C — Succession panels: FULL-SITE points (visual context), 
# Transient-ONLY statistics (matches Supplementary Table S6e exactly)
# =============================================================================


stopifnot(exists("bc_full"), exists("meta_mod"), exists("dist_corrected"),
          exists("corrected_site_cor"), exists("ct_j1"),
          exists("cols_env"), exists("theme_fig1"), exists("save_panel"))

# ---- 1. Full-site points for plotting (all environments, self-excluded) ----
build_succession_full <- function(site_id) {
  site_df <- meta_mod %>% filter(Site_clean == site_id) %>% arrange(depth_mid_cm)
  mar_ref <- meta_mod$sample[meta_mod$Site_clean == site_id & meta_mod$EnvironmentCombined == "Marine"]
  fw_ref  <- meta_mod$sample[meta_mod$Site_clean == site_id & meta_mod$EnvironmentCombined == "Freshwater"]
  
  mean_excl_self <- function(s, refs) {
    refs_use <- setdiff(refs, s)
    if (length(refs_use) == 0) return(NA_real_)
    mean(bc_full[s, refs_use])
  }
  
  site_df$dist_marine <- if (length(mar_ref)) sapply(site_df$sample, mean_excl_self, refs = mar_ref) else NA_real_
  site_df$dist_freshwater <- if (length(fw_ref)) sapply(site_df$sample, mean_excl_self, refs = fw_ref) else NA_real_
  site_df$marine_frac <- if (length(mar_ref) && length(fw_ref))
    round((1 - site_df$dist_marine) / ((1 - site_df$dist_marine) + (1 - site_df$dist_freshwater)), 3)
  else NA_real_
  site_df$Site_clean <- site_id
  site_df
}

succession_full <- bind_rows(
  build_succession_full("J1"), build_succession_full("J3"), build_succession_full("J4")
) %>%
  mutate(EnvironmentCombined = factor(EnvironmentCombined, levels = env_order),
         Site_clean = factor(Site_clean, levels = c("J1", "J3", "J4")))

cat("=== Points plotted per panel (should be J1=12, J3=15, J4=10) ===\n")
succession_full %>% count(Site_clean) %>% print()

# ---- 2. Statistics: Transient-only, from your ORIGINAL section-(e) objects ----
# corrected_site_cor / ct_j1 are already Transient-only (built from trans_meta).
# Verify they match Table S6e before proceeding:
cat("\n=== Transient-only stats (should match Table S6e: J3 rho_mar=0.861 J4=0.100) ===\n")
print(as.data.frame(corrected_site_cor))
cat(sprintf("J1 FW dist: rho=%.3f, p=%.4f (S6e target: 0.976, <0.001)\n",
            ct_j1$estimate, ct_j1$p.value))

y_lim_succ  <- c(0.2, 0.8)
shapes_site <- c(J1 = 21, J3 = 24, J4 = 22)
fmt_p <- function(p) ifelse(p < 0.001, "<0.001", sprintf("%.3f", p))
site_subtitle <- function(df, site_id) {
  d <- df %>% filter(Site_clean == site_id)
  sprintf("%s (%d\u2013%d cm, n=%d)", site_id,
          round(min(d$depth_mid_cm)), round(max(d$depth_mid_cm)), nrow(d))
}

# ---- 3. J1 panel: full-site points, Transient-only annotation ----
j1_plot_df <- succession_full %>% filter(Site_clean == "J1") %>%
  mutate(fw_similarity = 1 - dist_freshwater)

p_j1 <- ggplot(j1_plot_df, aes(depth_mid_cm, fw_similarity, fill = EnvironmentCombined)) +
  geom_hline(yintercept = 0.5, linetype = "dotted", colour = "grey55", linewidth = 0.5) +
  geom_smooth(method = "lm", se = TRUE, colour = "grey20", fill = "grey70",
              linewidth = 0.7, alpha = 0.15, linetype = "dashed") +
  geom_point(size = 3, alpha = 0.9, shape = shapes_site["J1"], colour = "grey15") +
  annotate("text", x = min(j1_plot_df$depth_mid_cm), y = y_lim_succ[2] * 0.97,
           hjust = 0, vjust = 1, size = 2.8, colour = "grey20", fontface = "italic",
           label = sprintf("FW dist: \u03c1=%.2f, p=%s\n(no Marine ref at J1; stat on Transient only, n=%d)",
                           ct_j1$estimate, fmt_p(ct_j1$p.value), nrow(dist_corrected %>% filter(Site_clean=="J1")))) +
  scale_fill_manual(values = cols_env, name = "Environment") +
  scale_y_continuous(limits = y_lim_succ, breaks = seq(0.2, 0.8, by = 0.1)) +
  labs(x = "Sediment depth (cm)", y = "Freshwater similarity fraction",
       subtitle = site_subtitle(succession_full, "J1")) +
  theme_fig1 + theme(legend.position = "none",
                     axis.text.x = element_text(angle = 45, hjust = 1, size = 12))

save_panel(p_j1, "Fig1C_succession_J1", w = 2.5, h = 2.5)

# ---- 4. J3/J4 panels: same pattern ----
make_marine_panel <- function(site_id) {
  ann <- corrected_site_cor %>% filter(Site_clean == site_id)
  n_trans <- dist_corrected %>% filter(Site_clean == site_id) %>% nrow()
  df <- succession_full %>% filter(Site_clean == site_id, !is.na(marine_frac))
  ggplot(df, aes(depth_mid_cm, marine_frac, fill = EnvironmentCombined)) +
    geom_hline(yintercept = 0.5, linetype = "dotted", colour = "grey55", linewidth = 0.5) +
    geom_smooth(aes(group = 1), method = "lm", se = TRUE, colour = "grey20", fill = "grey70",
                linewidth = 0.7, alpha = 0.15, linetype = "dashed") +
    geom_point(size = 3, alpha = 0.9, shape = shapes_site[site_id], colour = "grey15") +
    annotate("text", x = min(df$depth_mid_cm), y = y_lim_succ[1],
             hjust = 0, vjust = 0, size = 2.6, colour = "grey20", fontface = "italic",
             label = sprintf("marine frac: \u03c1=%.2f, p=%s\nFW dist: \u03c1=%.2f, p=%s\n(Transient only, n=%d)",
                             ann$rho_mar_frac, fmt_p(ann$p_mar_frac),
                             ann$rho_fresh, fmt_p(ann$p_fresh), n_trans)) +
    scale_fill_manual(values = cols_env, name = "Environment") +
    scale_y_continuous(limits = y_lim_succ, breaks = seq(0.2, 0.8, by = 0.1)) +
    labs(x = "Sediment depth (cm)", y = "Marine similarity fraction",
         subtitle = site_subtitle(succession_full, site_id)) +
    theme_fig1 + theme(legend.position = "none",
                       axis.text.x = element_text(angle = 45, hjust = 1, size = 12))
}

save_panel(make_marine_panel("J3"), "Fig1C_succession_J3", w = 2.5, h = 2.5)
save_panel(make_marine_panel("J4"), "Fig1C_succession_J4", w = 2.5, h = 2.5)

# =============================================================================
# 7. Genus-level depth analysis (Stouffer within-site)
# =============================================================================

# [FIX 9] Rename Site after join to avoid Site.x/Site.y ambiguity
trans_long <- prok_clean %>%
  filter(sample %in% trans_meta$sample) %>%
  group_by(sample) %>%
  mutate(relAb = reads / sum(reads, na.rm = TRUE)) %>%
  ungroup()

# [FIX 1] Stouffer using the unified stouffer_combine() function
genus_site_cor <- trans_long %>%
  group_by(Site_clean, taxon) %>%
  summarise(
    n_samples = n_distinct(sample),
    rho_site  = suppressWarnings(
      cor(relAb, depth_mid_cm, method = "spearman", use = "complete.obs")),
    p_site    = suppressWarnings(
      cor.test(relAb, depth_mid_cm, method = "spearman",
               exact = FALSE)$p.value),
    .groups = "drop"
  ) %>%
  filter(n_samples >= 5, !is.na(rho_site), !is.infinite(rho_site),
         abs(rho_site) < 1.0)

stouffer_full <- genus_site_cor %>%
  group_by(taxon) %>%
  filter(n() >= 2) %>%     # must appear in >=2 sites
  summarise(
    n_sites    = n(),
    sites_used = paste(sort(Site_clean), collapse = "+"),
    mean_rho   = tanh(mean(atanh(rho_site), na.rm = TRUE)),
    # [FIX 1] Unified formula: qnorm(1 - p/2) * sign(rho)
    stouffer_z = sum(qnorm(1 - pmax(p_site, 1e-10) / 2) * sign(rho_site),
                     na.rm = TRUE) / sqrt(n()),
    stouffer_p = 2 * pnorm(-abs(
      sum(qnorm(1 - pmax(p_site, 1e-10) / 2) * sign(rho_site), na.rm = TRUE) /
        sqrt(n()))),
    .groups = "drop"
  ) %>%
  mutate(
    p_adj     = p.adjust(stouffer_p, method = "BH"),
    direction = if_else(mean_rho > 0,
                        "Increases with depth", "Decreases with depth"),
    # Robust = also significant in site-adjusted LM (added below after LM step)
    robust = FALSE   # placeholder; updated after LM
  ) %>%
  arrange(p_adj, desc(abs(mean_rho)))

dim(stouffer_full)
write_csv(stouffer_full, file.path(out_tab, "Genus_withinSite_Stouffer.csv"))

# Stouffer-significant set (BH<0.10)
stouffer_sig <- stouffer_full %>%
  filter(p_adj < 0.10)

n_stouffer_sig <- nrow(stouffer_sig)
cat(sprintf("Within-site Stouffer BH<0.10: %d genera\n", n_stouffer_sig))

# Site-adjusted LM (sensitivity check — low power, n=26)
genus_lm <- trans_long %>%
  group_by(taxon) %>%
  filter(n_distinct(Site_clean) >= 2, n_distinct(sample) >= 8) %>%
  summarise(
    fit = list(tryCatch(
      lm(relAb ~ depth_mid_cm + Site_clean, data = cur_data()),
      error = function(e) NULL)),
    .groups = "drop"
  ) %>%
  filter(!sapply(fit, is.null)) %>%
  mutate(
    depth_coef = sapply(fit, function(m)
      tryCatch(coef(m)[["depth_mid_cm"]], error = function(e) NA_real_)),
    depth_p    = sapply(fit, function(m)
      tryCatch(summary(m)$coefficients["depth_mid_cm", "Pr(>|t|)"],
               error = function(e) NA_real_))
  ) %>%
  filter(!is.na(depth_p)) %>%
  mutate(p_adj_lm = p.adjust(depth_p, method = "BH")) %>%
  select(-fit)

# LM-significant set, but only among Stouffer taxa
lm_sig_taxa <- genus_lm %>%
  filter(p_adj_lm < 0.10,
         taxon %in% stouffer_sig$taxon) %>%
  pull(taxon)

stouffer_full <- stouffer_full %>%
  mutate(robust = taxon %in% lm_sig_taxa)

stouffer_sig <- stouffer_full %>% filter(p_adj < 0.10)

cat(sprintf("Robust (Stouffer BH<0.10 + LM BH<0.10): %d genera\n",
            sum(stouffer_sig$robust)))
write_csv(stouffer_full,
          file.path(out_tab, "Genus_withinSite_Stouffer.csv"))

n_stouffer_sig <- stouffer_sig %>% 
filter(robust == "TRUE")


# =============================================================================
# Panel E — Stouffer depth genera heatmap, split by site, with up/down labels
# =============================================================================

# 1. Stouffer-significant taxa and counts
n_stouffer <- nrow(n_stouffer_sig)
n_decr         <- sum(n_stouffer_sig$mean_rho < 0)
n_incr         <- sum(n_stouffer_sig$mean_rho > 0)

# Order taxa: decreasers (most negative) at top, increasers below
taxa_order_E <- n_stouffer_sig %>%
  arrange(mean_rho) %>%
  pull(taxon)

# 2. Sample order: Transient, by site (J4 → J3 → J1), shallow → deep
sample_order_E <- trans_meta %>%
  mutate(Site_clean = factor(Site_clean, levels = c("J4","J3","J1"))) %>%
  arrange(Site_clean, depth_mid_cm) %>%
  pull(sample)

# 3. Build long matrix: 13 taxa × Transient samples
stouffer_taxa <- n_stouffer_sig$taxon

heat_E <- as.data.frame(X_rel[sample_order_E, stouffer_taxa, drop = FALSE]) %>%
  tibble::rownames_to_column("sample") %>%
  tidyr::pivot_longer(-sample, names_to = "taxon", values_to = "rel_abund") %>%
  dplyr::left_join(
    trans_meta %>% dplyr::select(sample, Site_clean, depth_mid_cm),
    by = "sample"
  ) %>%
  dplyr::group_by(taxon) %>%
  dplyr::mutate(
    z       = as.numeric(scale(rel_abund)),
    z_clamp = pmax(pmin(z, 3), -3)
  ) %>%
  dplyr::ungroup() %>%
  dplyr::mutate(
    sample_f = factor(sample, levels = sample_order_E),
    taxon_f  = factor(taxon, levels = taxa_order_E)
  )

# 4. Heatmap with dashed line between decreasers and increasers
pE <- ggplot(heat_E,
             aes(x = sample_f, y = taxon_f, fill = z_clamp)) +
  geom_tile(color = "black") +
  facet_grid(~ Site_clean, scales = "free_x", space = "free_x") +
  # Horizontal divider between decreasing and increasing genera
  geom_hline(
    yintercept = n_decr + 0.5,
    colour = "grey20", linewidth = 0.8, linetype = "dashed"
  ) +
  # Direction labels (global, left side)
  annotate(
    "text",
    x        = 0.6,
    y        = n_decr - 0.4,
    label    = "\u2193 Decreases with depth",
    hjust    = 0, size = 3, colour = "grey20", fontface = "italic"
  ) +
  annotate(
    "text",
    x        = 0.6,
    y        = n_decr + 1.4,
    label    = "\u2191 Increases with depth",
    hjust    = 0, size = 3, colour = "grey20", fontface = "italic"
  ) +
  scale_fill_gradient2(
    name   = "Z(rel. abund.)\n[clamp ±3]",
    low    = "#2166AC", mid = "white", high = "#B2182B",
    limits = c(-3, 3), oob = scales::squish
  ) +
  scale_x_discrete(expand = c(0, 0)) +
  scale_y_discrete(expand = c(0, 0)) +
  labs(
    x       = "Sample (within site: shallow → deep)",
    y       = NULL
  ) +
  theme_fig1 +
  theme(
    axis.text.x     = element_text(size = 6, angle = 45, hjust = 1),
    axis.text.y     = element_text(size = 7.5, face = "italic"),
    strip.text      = element_text(size = 10, face = "bold"),
    legend.position = "right",
    plot.margin     = margin(t = 0)
  )

save_panel(pE, "Fig1E_stouffer_heatmap_sitesplit", w = 9, h = 5)

# Direction labels: place once, in leftmost facet, so J4 can't clip them.
# Levels of Site_clean must include "J1" first.
ann_dir <- data.frame(
  Site_clean = factor("J1", levels = levels(heat_E$Site_clean)),
  x          = 0.5,
  y          = c(n_decr - 0.25,
                 n_decr + 1.25),
  label      = c("\u2193 decreases with depth",
                 "\u2191 increases with depth")
)

pE <- ggplot(heat_E,
             aes(x = sample_f, y = taxon_f, fill = z_clamp)) +
  geom_tile(colour = "grey25") +                          # no comic-style borders
  facet_grid(~ Site_clean, scales = "free_x", space = "free_x") +
  
  # Divider between decreasing and increasing genera
  geom_hline(
    yintercept = n_decr + 0.5,
    colour     = "grey25",
    linewidth  = 0.4,
    linetype   = "dashed"
  ) +
  
  # Direction annotations — only in J1 facet, so no clipping in J4
  geom_text(
    data        = ann_dir,
    mapping     = aes(x = x, y = y, label = label),
    inherit.aes = FALSE,
    hjust       = 0,
    size        = 2.6,
    colour      = "grey25",
    fontface    = "italic"
  ) +
  
  # Self-documenting colour bar
  scale_fill_gradient2(
    name     = "Per-genus z-score\n(across transient samples)",
    low      = "#075A3A",
    mid      = "white",
    high     = "#431C53",
    midpoint = 0,
    limits   = c(-3, 3),
    oob      = scales::squish,
    breaks   = c(-3, 0, 3),
    labels   = c("\u2264 \u22123\n(low for genus)",
                 "0\n(genus mean)",
                 "\u2265 +3\n(high for genus)"),
    guide    = guide_colorbar(
      title.position  = "top",
      title.hjust     = 0.5,
      barheight       = unit(3.6, "cm"),
      barwidth        = unit(0.35, "cm"),
      ticks.colour    = "grey40",
      frame.colour    = "grey70",
      frame.linewidth = 0.3
    )
  ) +
  
  scale_x_discrete(expand = c(0, 0)) +
  scale_y_discrete(expand = c(0, 0)) +
  
  labs(
    x = "Sample (within site: shallow \u2192 deep)",
    y = NULL
  ) +
  
  theme_fig1 +
  theme(
    axis.text.x      = element_text(size = 12, angle = 45, hjust = 1),
    axis.text.y      = element_text(size = 12, face = "italic"),
    strip.text       = element_text(size = 10, face = "plain"),    # no bold
    strip.background = element_rect(fill = "grey95", colour = NA),
    panel.border     = element_rect(colour = "grey70",
                                    fill   = NA,
                                    linewidth = 0.4),
    panel.spacing.x  = unit(2, "pt"),
    legend.position  = "right",
    legend.title     = element_text(size = 12, lineheight = 1.0),
    legend.text      = element_text(size = 10, lineheight = 0.9),
    plot.margin      = margin(t = 2, r = 4, b = 2, l = 2)
  )

save_panel(pE, "Fig1E_stouffer_heatmap_sitesplit", w = 10, h = 5)

trans_long %>% filter(taxon == "Promethearchaeum") %>% count(sample > 0)
# Total Transient samples
n_trans <- n_distinct(trans_long$sample)

# How many have Promethearchaeum reads
n_present <- trans_long %>%
  filter(taxon == "Promethearchaeum") %>%
  n_distinct(.$sample)

# Actual read distribution
trans_long %>%
  filter(taxon == "Promethearchaeum") %>%
  select(sample, Site_clean, depth_mid_cm, relAb, reads) %>%
  arrange(Site_clean, depth_mid_cm) %>%
  print(n = Inf)


robust_taxa <- stouffer_sig %>% filter(robust) %>% pull(taxon)

rank_check <- trans_long %>%
  filter(taxon %in% robust_taxa) %>%
  arrange(taxon, Site_clean, depth_mid_cm) %>%
  group_by(taxon, Site_clean) %>%
  mutate(
    rank_depth = rank(depth_mid_cm, ties.method = "average"),
    rank_relAb = rank(relAb,        ties.method = "average"),
    violation  = abs(rank_depth - rank_relAb) > 0.5
  ) %>%
  summarise(
    n             = n(),
    n_violations  = sum(violation),
    frac_violated = round(n_violations / n, 2),
    min_reads     = min(reads),
    max_reads     = max(reads),
    prevalence    = n,          # all rows in trans_long are non-zero
    .groups       = "drop"
  )

# Wide summary: one row per taxon, columns per site
rank_check_wide <- rank_check %>%
  pivot_wider(
    id_cols     = taxon,
    names_from  = Site_clean,
    values_from = c(n, n_violations, frac_violated, min_reads),
    names_glue  = "{.value}_{Site_clean}"
  ) %>%
  left_join(
    stouffer_sig %>% filter(robust) %>%
      select(taxon, mean_rho, stouffer_z, p_adj, direction),
    by = "taxon"
  ) %>%
  arrange(desc(abs(mean_rho)))

print(rank_check_wide, n = Inf)
write_csv(rank_check_wide,
          file.path(out_tab, "DIAG_rankviolations_robust13.csv"))

# Summarise the damage by taxon
rank_check_wide %>%
  mutate(
    max_frac_violated = pmax(frac_violated_J1, frac_violated_J3,
                             frac_violated_J4, na.rm = TRUE),
    mean_frac_violated = rowMeans(
      cbind(frac_violated_J1, frac_violated_J3, frac_violated_J4),
      na.rm = TRUE),
    flag = case_when(
      max_frac_violated >= 0.80 ~ "HIGH NOISE — trend only, not gradient",
      max_frac_violated >= 0.50 ~ "MODERATE NOISE — directional but noisy",
      TRUE                      ~ "ACCEPTABLE"
    )
  ) %>%
  select(taxon, mean_rho, direction, mean_frac_violated,
         max_frac_violated, flag) %>%
  arrange(max_frac_violated) %>%
  print(n = Inf)

# Per-taxon per-site: visualise the actual depth-relAb relationship
# and compute leave-one-out stability of rho

loo_stability <- trans_long %>%
  filter(taxon %in% robust_taxa) %>%
  group_by(taxon, Site_clean) %>%
  group_modify(~ {
    df <- .x %>% arrange(depth_mid_cm)
    n  <- nrow(df)
    if (n < 5) return(tibble(loo_rho_min = NA, loo_rho_max = NA,
                             loo_rho_sd = NA, full_rho = NA))
    full_rho <- cor(df$depth_mid_cm, df$relAb, method = "spearman")
    loo_rhos <- sapply(seq_len(n), function(i) {
      cor(df$depth_mid_cm[-i], df$relAb[-i], method = "spearman")
    })
    tibble(
      full_rho    = round(full_rho, 3),
      loo_rho_min = round(min(loo_rhos), 3),
      loo_rho_max = round(max(loo_rhos), 3),
      loo_rho_sd  = round(sd(loo_rhos),  3),
      loo_sign_stable = all(sign(loo_rhos) == sign(full_rho))
    )
  }) %>%
  ungroup()

print(loo_stability, n = Inf)
write_csv(loo_stability,
          file.path(out_tab, "DIAG_LOO_stability_robust13.csv"))

# loo_sign_stable = TRUE at all three sites → the direction does not flip when any single sample is removed → the trend is robust
# 


tab_S9 <- stouffer_full %>%
  dplyr::filter(p_adj < 0.10) %>%   # 16 Stouffer-significant genera
  dplyr::select(
    taxon,
    mean_rho,
    stouffer_z,
    p_adj,
    direction,
    robust
  ) %>%
  dplyr::arrange(direction, mean_rho)

readr::write_csv(tab_S9, file.path(out_tab, "Table_S9_depth_associated_genera.csv"))

tab_S12 <- loo_stability %>%
  dplyr::arrange(taxon, Site_clean)

readr::write_csv(tab_S12, file.path(out_tab, "Table_S12_loo_depth_trend_stability.csv"))

# Taxon order: decreasers at top (most negative mean_rho), increasers below
taxon_order <- stouffer_sig %>%
  filter(robust) %>%
  arrange(mean_rho) %>%
  pull(taxon)

# =============================================================================
# 1. Compute LOO stability with list-column
# =============================================================================
loo_stability <- trans_long %>%
  filter(taxon %in% robust_taxa) %>%
  group_by(taxon, Site_clean) %>%
  group_modify(~ {
    df <- .x %>% arrange(depth_mid_cm)
    n  <- nrow(df)
    if (n < 5) return(tibble(
      full_rho        = NA_real_,
      loo_rho_min     = NA_real_,
      loo_rho_max     = NA_real_,
      loo_rho_sd      = NA_real_,
      loo_sign_stable = NA,
      loo_rhos        = list(NA_real_)
    ))
    
    full_rho <- cor(df$depth_mid_cm, df$relAb, method = "spearman")
    loo_rhos <- sapply(seq_len(n), function(i) {
      cor(df$depth_mid_cm[-i], df$relAb[-i], method = "spearman")
    })
    
    tibble(
      full_rho        = round(full_rho, 3),
      loo_rho_min     = round(min(loo_rhos), 3),
      loo_rho_max     = round(max(loo_rhos), 3),
      loo_rho_sd      = round(sd(loo_rhos), 3),
      loo_sign_stable = all(sign(loo_rhos) == sign(full_rho)),
      loo_rhos        = list(loo_rhos)
    )
  }) %>%
  ungroup()

# =============================================================================
# 2. Unnest to long format for LOO dots
# =============================================================================
loo_long <- loo_stability %>%
  tidyr::unnest_longer(loo_rhos) %>%
  mutate(
    loo_rho   = loo_rhos,
    low_power = (Site_clean == "J4"),
    stability = case_when(
      loo_sign_stable & loo_rho_sd <= 0.15 ~ "Stable",
      loo_sign_stable & loo_rho_sd >  0.15 ~ "High LOO variance",
      !loo_sign_stable                      ~ "Sign unstable"
    ),
    stability = factor(stability, levels = c("Stable", "High LOO variance", "Sign unstable")),
    taxon = factor(taxon, levels = taxon_order)
  ) %>%
  select(-loo_rhos)

# =============================================================================
# 3. Wide format for full-ρ points
# =============================================================================
loo_plot_df <- loo_stability %>%
  mutate(
    low_power = (Site_clean == "J4"),
    stability = case_when(
      loo_sign_stable & loo_rho_sd <= 0.15 ~ "Stable",
      loo_sign_stable & loo_rho_sd >  0.15 ~ "High LOO variance",
      !loo_sign_stable                      ~ "Sign unstable"
    ),
    stability = factor(stability, levels = c("Stable", "High LOO variance", "Sign unstable")),
    taxon = factor(taxon)
  )

# =============================================================================
# 4. Stability palette
# =============================================================================
stab_cols <- c(
  "Stable"            = "#7CC67E",
  "High LOO variance" = "#F8B849",
  "Sign unstable"     = "#FD4179"
)

# =============================================================================
# 5. Plot
# =============================================================================
p_loo <- ggplot() +
  geom_vline(xintercept = 0, linetype = "dashed",
             colour = "grey60", linewidth = 0.4) +
  geom_hline(yintercept = y_div, colour = "grey50",
             linewidth = 0.35) +
  
  geom_jitter(
    data    = loo_long,
    mapping = aes(x = loo_rho, y = taxon),
    height  = 0.20,
    width   = 0,
    size    = 2,
    fill  = "grey85",
    color = "black",
    stroke  = 0.3,pch = 21,
    show.legend = FALSE
  ) +
  
  geom_point(
    data    = loo_plot_df,
    mapping = aes(x = full_rho, y = taxon,
                  fill = stability),
    size = 3, 
    pch = 21
  ) +
  
  geom_text(
    data        = ann_dir,
    mapping     = aes(x = x, y = y, label = label),
    inherit.aes = FALSE,
    hjust       = 0,
    size        = 2.7,
    colour      = "grey25",
    fontface    = "italic"
  ) +
  
  facet_grid(. ~ Site_clean, scales = "free_x") +
  
  scale_fill_manual(values = stab_cols,
                      name = "LOO stability", drop = FALSE) +
  scale_size_manual(values  = c(`FALSE` = 2.6, `TRUE` = 2.4), guide = "none") +
  scale_alpha_manual(values = c(`FALSE` = 1, `TRUE` = 0.55), guide = "none") +
  scale_x_continuous(
    limits = c(-1.05, 1.05),
    breaks = c(-1, -0.5, 0, 0.5, 1),
    labels = c("−1", "−0.5", "0", "0.5", "1"),
    expand = expansion(mult = c(0, 0.02))
  ) +
  
  labs(
    x       = "Spearman ρ (depth vs relative abundance)",
    y       = NULL,
    caption = paste(
      "Large point: per-site Spearman ρ. Small grey dots: leave-one-out (LOO) resamples.",
      "Stability — Stable: sign never flips; High variance: SD > 0.15; Sign unstable: sign flips in ≥1 LOO.",
      "J4 (open, faded) is underpowered (n = 5); instability there is not evidence against the signal.",
      sep = "\n"
    )
  ) +
  
  theme_fig1 +
  theme(
    axis.text.y      = element_text(face = "italic", size = 12),
    axis.text.x      = element_text(size = 11),
    strip.text       = element_text(size = 9, face = "plain"),
    strip.background = element_rect(fill = "grey95", colour = NA),
    panel.border     = element_rect(colour = "grey70", fill = NA,
                                    linewidth = 0.4),
    panel.spacing.x  = unit(4, "pt"),
    panel.grid.major.y = element_line(colour = "grey95", linewidth = 0.3),
    panel.grid.minor   = element_blank(),
    legend.position  = "bottom",
    legend.box       = "horizontal",
    legend.title     = element_text(size = 8),
    legend.text      = element_text(size = 7.5),
    plot.caption     = element_text(size = 7, colour = "grey35",
                                    hjust = 0, lineheight = 1.2)
  )

save_panel(p_loo, "FigE_LOO_stability_robust13", w = 5, h = 5)


# ── Classify genera into Tiers based on LOO + rank-violation ─────────────────
loo_j1j3_summary <- loo_stability %>%
  filter(Site_clean %in% c("J1", "J3")) %>%
  group_by(taxon) %>%
  summarise(
    j1j3_sign_stable = all(loo_sign_stable, na.rm = TRUE),
    j1j3_mean_sd     = mean(loo_rho_sd, na.rm = TRUE),
    .groups = "drop"
  )

stouffer_sig_tiered <- stouffer_sig %>%
  filter(robust) %>%
  left_join(loo_j1j3_summary, by = "taxon") %>%
  mutate(
    tier = case_when(
      taxon == "Serratia"      ~ "Flagged (reagent contaminant)",
      taxon == "Sideroxydans"  ~ "Flagged (J4 sign reversal)",
      j1j3_sign_stable & j1j3_mean_sd <= 0.10 ~ "Tier 1 (strong, stable)",
      j1j3_sign_stable & j1j3_mean_sd <= 0.15 ~ "Tier 2 (moderate, stable)",
      TRUE ~ "Flagged (unstable)"
    )
  ) %>%
  arrange(tier, mean_rho)

cat("\n── Genus Tier classification ──\n")
print(stouffer_sig_tiered %>% count(tier))

cat("\nTier 1 genera:\n")
print(stouffer_sig_tiered %>% filter(tier == "Tier 1 (strong, stable)") %>%
        select(taxon, mean_rho, direction, j1j3_mean_sd))

cat("\nTier 2 genera:\n")
print(stouffer_sig_tiered %>% filter(tier == "Tier 2 (moderate, stable)") %>%
        select(taxon, mean_rho, direction, j1j3_mean_sd))

cat("\nFlagged genera:\n")
print(stouffer_sig_tiered %>% filter(str_detect(tier, "Flagged")) %>%
        select(taxon, mean_rho, direction, tier))

write_csv(stouffer_sig_tiered,
          file.path(out_tab, "GenuswithinSite_Stouffer_tiered.csv"))


# =============================================================================
# 9. DamageProfiler — load and parse
# =============================================================================

theme_dmg <- theme_bw(base_size = 11) +
  theme(
    panel.grid.major.x = element_line(colour = "grey92", linewidth = 0.3),
    panel.grid.major.y = element_blank(),
    panel.grid.minor   = element_blank(),
    axis.text.x        = element_text(angle = 35, hjust = 1, face = "italic",
                                      size = 11),
    axis.text.y        = element_text(size = 11),
    legend.position    = "right",
    strip.background   = element_rect(fill = "grey95"),
    plot.title         = element_text(face = "bold", size = 12),
    plot.subtitle      = element_text(size = 10, colour = "grey40")
  )
# =============================================================================
# SPECIES LOOKUP — from taxpasta lineage (all domains, species rank)
# =============================================================================
species_lookup <- K_species %>%
  select(taxonomy_id, name, domain, phylum, class,
         order, family, genus, species) %>%
  distinct() %>%
  mutate(taxonomy_id = as.character(taxonomy_id))

# Add genus-rank rows in case DamageProfiler ran on genus-level references
genus_lookup <- K %>%
  filter(rank == "genus",
         domain %in% c("Bacteria", "Archaea", "Eukaryota", "Viruses")) %>%
  mutate(
    taxonomy_id = as.character(taxonomy_id),
    species     = name
  ) %>%
  select(taxonomy_id, name, domain, phylum, class,
         order, family, genus = name, species) %>%
  distinct()

# Combined lookup: species rows take priority over genus-rank rows
taxid_lookup <- bind_rows(species_lookup, genus_lookup) %>%
  distinct(taxonomy_id, .keep_all = TRUE)

cat("Unique taxids in lookup:", nrow(taxid_lookup), "\n")
cat("Unique genera in lookup:", n_distinct(taxid_lookup$genus), "\n")

# =============================================================================
# DAMAGEPROFILER — parse all folders
# =============================================================================
damage_annotated <- readRDS( "../2551_Tables/compMap/damage_summary_merged_annotated.rds")

damage_annotated <- damage_annotated %>%
  mutate(
    auth_5p = case_when(
      ct_5p_pos1 >= 0.10 ~ "High (>=10%)",
      ct_5p_pos1 >= 0.05 ~ "Moderate (5-10%)",
      ct_5p_pos1 <  0.05 ~ "Low (<5%)",
      TRUE               ~ NA_character_
    ),
    auth_5p = factor(auth_5p,
                     levels = c("High (>=10%)", "Moderate (5-10%)", "Low (<5%)")),
    auth_pass = ct_5p_pos1 >= 0.05 & ga_3p_pos1 >= 0.03
  )

cat("\n=== Authentication tier breakdown (all taxa) ===\n")
print(
  damage_annotated %>%
    filter(!is.na(auth_5p)) %>%
    count(auth_5p) %>%
    mutate(pct = round(n / sum(n) * 100, 1))
)

cat("\n=== Median 5p C->T by environment ===\n")
print(
  damage_annotated %>%
    filter(!is.na(EnvironmentCombined)) %>%
    group_by(EnvironmentCombined) %>%
    summarise(
      n        = n(),
      median   = round(median(ct_5p_pos1, na.rm = TRUE), 4),
      pct_ge5  = round(mean(ct_5p_pos1 >= 0.05, na.rm = TRUE) * 100, 1),
      pct_ge10 = round(mean(ct_5p_pos1 >= 0.10, na.rm = TRUE) * 100, 1),
      .groups  = "drop"
    )
)

write_csv(
  damage_annotated,
  file.path(out_tab, "DamageProfiler_annotated_all.csv")
)


# =============================================================================
# GENUS-LEVEL AGGREGATE — ALL genera (read-weighted)
# =============================================================================
# Read counts per (sample, taxid) from K_species
reads_per_taxid_long <- K_species %>%
  mutate(taxonomy_id = as.character(taxonomy_id)) %>%
  select(taxid = taxonomy_id, all_of(sample_cols)) %>%
  pivot_longer(cols      = all_of(sample_cols),
               names_to  = "sample",
               values_to = "reads") %>%
  filter(!is.na(reads), reads > 0)

damage_genus_all <- damage_annotated %>%
  filter(!is.na(genus)) %>%
  left_join(reads_per_taxid_long, by = c("sample", "taxid")) %>%
  mutate(reads = replace_na(reads, 1L)) %>%
  group_by(sample, genus, domain, phylum,
           EnvironmentCombined, Site_clean, depth_mid_cm) %>%
  summarise(
    ct_pos1_wmean    = weighted.mean(ct_5p_pos1, w = reads, na.rm = TRUE),
    ga_pos1_wmean    = weighted.mean(ga_3p_pos1, w = reads, na.rm = TRUE),
    n_species_taxids = n(),
    total_reads      = sum(reads, na.rm = TRUE),
    .groups          = "drop"
  ) %>%
  mutate(
    auth_pass  = ct_pos1_wmean >= 0.05 & ga_pos1_wmean >= 0.03,
    auth_tier  = case_when(
      ct_pos1_wmean >= 0.10 ~ "High (>=10%)",
      ct_pos1_wmean >= 0.05 ~ "Moderate (5-10%)",
      TRUE                  ~ "Low (<5%)"
    ),
    auth_tier = factor(auth_tier,
                       levels = c("High (>=10%)", "Moderate (5-10%)", "Low (<5%)"))
  )

cat("\n=== Genus-level damage summary (all genera) ===\n")
print(
  damage_genus_all %>%
    group_by(auth_tier) %>%
    summarise(n_genus_sample_pairs = n(), .groups = "drop")
)

cat("\n=== Focal genera damage summary ===\n")
print(
  damage_genus_all %>%
    group_by(genus) %>%
    summarise(
      n_pairs  = n(),
      med_ct   = round(median(ct_pos1_wmean, na.rm = TRUE), 3),
      pct_ge5  = round(mean(ct_pos1_wmean >= 0.05, na.rm = TRUE) * 100, 1),
      pct_ge10 = round(mean(ct_pos1_wmean >= 0.10, na.rm = TRUE) * 100, 1),
      med_ga   = round(median(ga_pos1_wmean, na.rm = TRUE), 3),
      .groups  = "drop"
    ) %>%
    arrange(desc(med_ct))
)

write_csv(damage_genus_all,
          file.path(out_tab, "/DamageProfiler_genus_aggregated_all.csv"))

# =============================================================================
# focal_genera — the 13 LOO-validated depth-correlated genera
# Derived from loo_plot_df, ordered by median full_rho (decreasers first)
# =============================================================================
focal_genera <- loo_plot_df %>%
  group_by(taxon) %>%
  summarise(med_rho = median(full_rho), .groups = "drop") %>%
  arrange(med_rho) %>%
  pull(taxon) %>%
  as.character()

cat("focal_genera (n =", length(focal_genera), "):\n")
print(focal_genera)

focal_meta <- loo_plot_df %>%
  group_by(taxon) %>%
  summarise(
    med_rho       = median(full_rho),
    n_stable      = sum(stability == "Stable"),
    n_sites       = n(),
    any_sign_unstable = any(stability == "Sign unstable"),
    robust        = sum(stability == "Stable") == n_distinct(Site_clean) &
      !any(low_power),
    .groups = "drop"
  ) %>%
  arrange(med_rho)

print(focal_meta, n = Inf)

# =============================================================================
# Shared auth colour scale
# =============================================================================
auth_cols <- c(
  "High (>=10%)"     = "#B2182B",
  "Moderate (5-10%)" = "#F4A582",
  "Low (<5%)"        = "#AAAAAA"
)

# =============================================================================
# Panel A: 5' C->T distribution per environment
# Use damage_annotated (per sample x taxid), filter to Bacteria + Archaea only
# =============================================================================
pDam_A <- damage_annotated %>%
  filter(!is.na(EnvironmentCombined),
         !is.na(ct_5p_pos1),
         domain %in% c("Bacteria", "Archaea")) %>%
  ggplot(aes(x = EnvironmentCombined, y = ct_5p_pos1,
             fill = EnvironmentCombined)) +
  geom_hline(yintercept = 0.10, linetype = "dashed",
             colour = "#B2182B", linewidth = 0.6) +
  geom_hline(yintercept = 0.05, linetype = "dotted",
             colour = "#F4A582", linewidth = 0.6) +
  geom_boxplot(outlier.shape = NA, alpha = 0.5, linewidth = 0.5) +
  geom_jitter(aes(colour = EnvironmentCombined),
              width = 0.15, size = 1.5, alpha = 0.1,  pch = 21) +
  annotate("text", x = 0.55, y = 0.105, label = "10% threshold",
           hjust = 0, size = 2.8, colour = "#B2182B", fontface = "italic") +
  annotate("text", x = 0.55, y = 0.055, label = "5% threshold",
           hjust = 0, size = 2.8, colour = "#D6604D", fontface = "italic") +
  scale_fill_manual(values = cols_env, guide = "none") +
  scale_colour_manual(values = cols_env, guide = "none") +
  scale_y_continuous(labels = percent_format(accuracy = 1)) +
  labs(tag = "A",
       title = "5′ C→T damage at terminal position (all prokaryotic taxa)",
       x = NULL, y = "C→T frequency (position 1)") +
  theme_fig1

# =============================================================================
# Panel B: 5' C->T vs 3' G->A scatter
# =============================================================================
pDam_B <- damage_annotated %>%
  filter(!is.na(ct_5p_pos1), !is.na(ga_3p_pos1),
         !is.na(EnvironmentCombined),
         domain %in% c("Bacteria", "Archaea")) %>%
  ggplot(aes(x = ct_5p_pos1, y = ga_3p_pos1,
             colour = EnvironmentCombined,
             shape  = EnvironmentCombined)) +
  geom_abline(slope = 1, intercept = 0,
              colour = "grey70", linetype = "dashed", linewidth = 0.5) +
  geom_vline(xintercept = 0.05, colour = "#F4A582",
             linetype = "dotted", linewidth = 0.5) +
  geom_hline(yintercept = 0.05, colour = "#F4A582",
             linetype = "dotted", linewidth = 0.5) +
  geom_point(size = 2, alpha = 0.65) +
  scale_colour_manual(values = cols_env, name = "Environment") +
  scale_shape_manual(
    values = c(Marine = 17, Transient = 19, Freshwater = 15),
    name   = "Environment"
  ) +
  scale_x_continuous(labels = percent_format(accuracy = 1)) +
  scale_y_continuous(labels = percent_format(accuracy = 1)) +
  labs(tag     = "B",
       title   = "5′ C→T vs 3′ G→A (position 1)",
       x       = "5′ C→T (pos 1)",
       y       = "3′ G→A (pos 1)")+
  theme_fig1+
  theme(legend.position = "none")+ 
  coord_flip()

# =============================================================================
# Panel C: Top 20 genera by median 5' C->T
# Use damage_genus_all (genus-aggregated, read-weighted)
# =============================================================================
genus_summary <- damage_genus_all %>%
  filter(domain %in% c("Bacteria", "Archaea")) %>%
  group_by(genus) %>%
  summarise(
    n          = n(),
    median_ct  = median(ct_pos1_wmean, na.rm = TRUE),
    pct_above5 = mean(ct_pos1_wmean >= 0.05, na.rm = TRUE) * 100,
    .groups    = "drop"
  ) %>%
  filter(n >= 3) %>%
  arrange(desc(median_ct)) %>%
  mutate(is_focal = genus %in% focal_genera)

# Diagnostic: which focals are present / absent in damage data?
cat("\n=== Focal genera coverage in damage panel ===\n")
focal_status <- tibble(genus = focal_genera) %>%
  left_join(genus_summary %>% select(genus, n, median_ct), by = "genus") %>%
  mutate(included = !is.na(n))
print(focal_status, n = Inf)

# write_csv(focal_meta, file.path(out_tab, "26515_focal_meta.csv"))
# =============================================================================
# Final panel set: top 10 by median + all focal genera (with n >= 3)
# =============================================================================
genus_damage_top <- genus_summary %>%
  mutate(in_top10 = row_number() <= 10) %>%
  filter(in_top10 | is_focal) %>%
  mutate(
    genus_f    = factor(genus, levels = rev(genus)),   # highest median = top of plot
    auth_level = case_when(
      median_ct >= 0.10 ~ "High (>=10%)",
      median_ct >= 0.05 ~ "Moderate (5-10%)",
      TRUE              ~ "Low (<5%)"
    ),
    auth_level = factor(auth_level, levels = names(auth_cols))
  )

cat("\n=== Genera in panel C ===\n")
cat("Total:", nrow(genus_damage_top),
    "| top-10 only:",  sum(genus_damage_top$in_top10  & !genus_damage_top$is_focal),
    "| focal only:",   sum(!genus_damage_top$in_top10 &  genus_damage_top$is_focal),
    "| both:",         sum(genus_damage_top$in_top10  &  genus_damage_top$is_focal), "\n")
print(genus_damage_top %>%
        select(genus, n, median_ct, auth_level, is_focal, in_top10) %>%
        as.data.frame())

cat("\n=== Top 20 genera by median 5' C->T ===\n")
print(genus_damage_top %>%
        select(genus, n, median_ct, pct_above5, auth_level, is_focal) %>%
        as.data.frame())


# =============================================================================
# Panel C: Per-sample 5′ C→T per genus — strip + median crossbar
# Replaces the lollipop. Uses damage_genus_all directly (one row per sample×genus).
# =============================================================================

# Top 20 genera by median (already built earlier as `genus_damage_top`)
top20 <- genus_damage_top |>
  arrange(desc(median_ct)) |>
  slice_head(n = 20) |>
  select(genus, auth_level, is_focal, n)

# Per-sample×genus rows for those 20 genera
strip_data <- damage_genus_all |>
  filter(domain %in% c("Bacteria", "Archaea")) |>
  semi_join(top20, by = "genus") |>
  left_join(top20 |> select(genus, auth_level), by = "genus") |>
  mutate(genus_f = factor(genus, levels = rev(top20$genus)))   # top of plot = highest median

# Y-axis face: bold italic for focal, italic for the rest
y_face <- ifelse(
  top20$is_focal[match(levels(strip_data$genus_f), top20$genus)],
  "bold.italic", "italic"
)

pDam_C <- ggplot(strip_data, aes(y = genus_f, x = ct_pos1_wmean)) +
  # (Threshold vlines stay at the top — drawn first)
  geom_vline(xintercept = 0.05, linetype = "dotted",
             colour = "#F4A582", linewidth = 0.45) +
  geom_vline(xintercept = 0.10, linetype = "dashed",
             colour = "#B2182B", linewidth = 0.45) +
  
  # NEW: boxplot — median + IQR + 1.5×IQR whiskers, no outlier marks
  geom_boxplot(
    aes(group = genus_f, fill = auth_level ),
    width         = 0.55,
    # fill          = "white",
    colour        = "grey25",
    linewidth     = 0.35,
    alpha         = 0.2,        # let dots show through inside the box
    outlier.shape = NA,          # outliers are already plotted as dots
    show.legend   = FALSE
  ) +
  
  # Per-sample×genus dots (drawn last so they sit on top)
  geom_jitter(aes(fill = auth_level),
              height = 0.18, width = 0,
              alpha  = 0.6,
              size   = 1.4,
              pch = 21, color = "black",
              stroke = 0.5) +
  
  scale_fill_manual(values = auth_cols, name = "Auth. level", drop = FALSE) +
  scale_x_continuous(
    labels = scales::percent_format(accuracy = 1),
    breaks = seq(0, 0.50, 0.10),
    expand = expansion(mult = c(0.02, 0.05))
  ) + 
  coord_cartesian(xlim = c(0, 0.50), clip = "on") +
  
  labs(
    tag     = "C",
    title   = "Per-sample 5\u2032 C\u2192T per genus (top 20 by median; n \u2265 3 sample\u00d7genus pairs)",
    x       = "5\u2032 C\u2192T frequency (position 1)",
    y       = NULL,
    caption = "Each dot = one sample\u00d7genus pair (read-weighted mean within that sample\u00d7genus). Dark crossbar = median across samples. Focal (depth-correlated) genera in bold."
  ) +
  
  theme_fig1 +
  theme(
    axis.text.y        = element_text(size = 11, face = y_face),
    axis.text.x        = element_text(size = 11),
    panel.grid.major.y = element_line(colour = "grey95", linewidth = 0.3),
    panel.grid.major.x = element_blank(),
    panel.border       = element_rect(colour = "grey70", fill = NA, linewidth = 0.4),
    plot.title         = element_text(size = 10, face = "plain"),
    plot.caption       = element_text(size = 7, colour = "grey30",
                                      hjust = 0, lineheight = 1.1),
    legend.position    = "right",
    legend.title       = element_text(size = 12),
    legend.text        = element_text(size = 10)
  )

pDam_C
# save_panel(pDam_C, "Fig_damage_C_strip", w = 8, h = 5)

# =============================================================================
# Panel D: damage vs depth — Transient only, per sample (genus-aggregated median)
# =============================================================================
dmg_transient_depth <- damage_genus_all %>%
  filter(EnvironmentCombined == "Transient",
         domain %in% c("Bacteria", "Archaea"),
         !is.na(depth_mid_cm)) %>%
  group_by(sample, Site_clean, depth_mid_cm) %>%
  summarise(
    median_ct = median(ct_pos1_wmean, na.rm = TRUE),
    n_genera  = n(),
    .groups   = "drop"
  )

pDam_D <- ggplot(dmg_transient_depth,
                 aes(x = depth_mid_cm, y = median_ct,
                     fill = Site_clean, shape = Site_clean)) +
  geom_hline(yintercept = 0.05, linetype = "dotted",
             colour = "#F4A582", linewidth = 0.5) +
  geom_hline(yintercept = 0.10, linetype = "dashed",
             colour = "#B2182B", linewidth = 0.5) +
  geom_smooth(aes(group = 1), method = "lm", se = TRUE,
              colour = "grey20", fill = "grey70",
              alpha = 0.15, linewidth = 0.7, linetype = "dashed") +
  geom_point(size = 3, alpha = 0.85) +
  scale_fill_manual(values = c("#71797E", "#71797E", "#71797E"), name = "Site") +
  scale_shape_manual(values = c(J1 = 21, J3 = 22, J4 = 24), name = "Site") +
  scale_y_continuous(labels = percent_format(accuracy = 1)) +
  labs(tag      = "D",
       title    = "Per-sample median 5′ C→T vs depth (Transient)",
       x        = "Sediment depth (cm)",
       y        = "Median 5′ C→T across genera (pos 1)",
       subtitle = "Each point = one sample; value = median across all genera in that sample") +
  theme_fig1+
  theme(legend.position = "none")

# =============================================================================
# Compose
# =============================================================================
p_damage_fig <- (pDam_A + pDam_B) / (pDam_C + pDam_D) +
 

save_panel(pDam_A, "FigSA_damage_authentication", 3, 3)
save_panel(pDam_B, "FigSB_damage_authentication", 3, 3)

save_panel(pDam_D, "FigSD_damage_authentication", 3, 3)

# =============================================================================
# 11. Focal genera damage figure
# =============================================================================

# Compute separator line position from data, not hardcoded
n_decreasers <- sum(focal_meta$med_rho < 0)
separator_y  <- n_decreasers + 0.5   # focal_genera ordered decreasers-first

dmg_focal_summary <- damage_genus_all %>%
  filter(genus %in% focal_genera) %>%
  group_by(genus) %>%
  summarise(
    n         = n(),
    median_ct = median(ct_pos1_wmean, na.rm = TRUE),
    pct_ge5   = mean(ct_pos1_wmean >= 0.05, na.rm = TRUE) * 100,
    pct_ge10  = mean(ct_pos1_wmean >= 0.10, na.rm = TRUE) * 100,
    median_ga = median(ga_pos1_wmean, na.rm = TRUE),
    .groups   = "drop"
  ) %>%
  left_join(
    focal_meta %>% select(taxon, med_rho, robust, any_sign_unstable),
    by = c("genus" = "taxon")
  ) %>%
  mutate(
    direction  = ifelse(med_rho < 0, "Decreases with depth", "Increases with depth"),
    auth_level = case_when(
      median_ct >= 0.10 ~ "High (>=10%)",
      median_ct >= 0.05 ~ "Moderate (5-10%)",
      TRUE              ~ "Low (<5%)"
    ),
    auth_level = factor(auth_level, levels = names(auth_cols)),
    genus      = factor(genus, levels = focal_genera)
  )

# Report which focal genera have NO damage data at all
focal_missing_dmg <- setdiff(focal_genera, unique(damage_genus_all$genus))
if (length(focal_missing_dmg) > 0) {
  cat("Focal genera with NO damage data (absent from competitive mapping reference):\n")
  cat(paste(focal_missing_dmg, collapse = ", "), "\n")
}

cat("\n=== Focal genera damage authentication ===\n")
print(
  dmg_focal_summary %>%
    select(genus, direction, robust, n, median_ct, pct_ge5, pct_ge10,
           median_ga, auth_level, med_rho) %>%
    arrange(med_rho) %>%
    as.data.frame()
)

write_csv(dmg_focal_summary,file.path(out_tab, "DamageProfiler_focal13_summary_only11.csv"))
# =============================================================================
# Focal genera damage — genus + taxid level, styled to match narrative figures
# =============================================================================

# ── Reliable flag: ≥200 reads per (sample × taxid) ───────────────────────────
# reads_per_taxid_long already exists from the aggregation block above
reads_focal <- reads_per_taxid_long %>%
  group_by(sample, taxid) %>%
  summarise(total_reads = sum(reads, na.rm = TRUE), .groups = "drop") %>%
  mutate(reliable = total_reads >= 200,
         taxid    = as.character(taxid))

# ── Base damage data: focal genera only ──────────────────────────────────────
focal_dmg_base <- damage_annotated %>%
  filter(genus %in% focal_genera,
         !is.na(ct_5p_pos1),
         !is.na(EnvironmentCombined)) %>%
  left_join(reads_focal, by = c("sample", "taxid")) %>%
  mutate(
    reliable     = replace_na(reliable, FALSE),
    dot_alpha    = if_else(reliable, 0.75, 0.2),
    total_reads  = replace_na(total_reads, 0L)
  ) %>%
  mutate(EnvironmentCombined = factor(EnvironmentCombined, levels = env_order))


taxa_no_damage_focal <- setdiff(focal_genera,
                                unique(focal_dmg_base$genus))
cat("Focal genera with NO damage data:", paste(taxa_no_damage_focal, collapse = ", "), "\n")
# Focal genera with NO damage data: Planctomyces, Pirellulimonas 

# ── Genus order: by median C->T descending ───────────────────────────────────
focal_genus_order <- focal_dmg_base %>%
  group_by(genus) %>%
  summarise(median_ct = median(ct_5p_pos1, na.rm = TRUE), .groups = "drop") %>%
  arrange(desc(median_ct)) %>%
  pull(genus)

focal_dmg_base <- focal_dmg_base %>%
  mutate(genus_f = factor(genus, levels = focal_genus_order))

# Environment medians per genus
env_med_genus <- focal_dmg_base %>%
  group_by(genus_f, EnvironmentCombined) %>%
  summarise(env_median = median(ct_5p_pos1, na.rm = TRUE), .groups = "drop")

# ── FIGURE 1: GENUS LEVEL ────────────────────────────────────────────────────
p_focal_genus <- ggplot(focal_dmg_base,
                        aes(x = genus_f, y = ct_5p_pos1)) +
  geom_hline(yintercept = 0.05, linetype = "dashed",
             colour = "grey50", linewidth = 0.5) +
  geom_hline(yintercept = 0.10, linetype = "dashed",
             colour = "#B2182B", linewidth = 0.5) +
  
  # Boxplot per environment per genus — no outlier points (shown by jitter)
  geom_boxplot(
    aes(fill = EnvironmentCombined, group = interaction(genus_f, EnvironmentCombined)),
    outlier.shape = NA,
    alpha    = 0.45,
    linewidth = 0.4,
    width    = 0.65,
    colour   = "grey30",
    position = position_dodge(width = 0.75)
  ) +
  
  # Jitter on top — position_jitterdodge aligns dots with their boxplot
  geom_point(
    aes(fill  = EnvironmentCombined,
        shape = Site_clean,
        alpha = dot_alpha,
        group = EnvironmentCombined),
    colour   = "black",
    stroke   = 0.45,
    size     = 2.2,
    position = position_jitterdodge(jitter.width = 0.15, dodge.width = 0.75)
  ) +
  scale_alpha_identity(guide = "none") +
  
  # Overall genus median tick
  stat_summary(fun = median, geom = "point",
               shape = 95, size = 10,
               colour = "grey20", show.legend = FALSE) +
  
  annotate("text", x = 0.6, y = 0.051, label = "5%",
           hjust = 0, size = 2.8, colour = "grey50") +
  annotate("text", x = 0.6, y = 0.101, label = "10%",
           hjust = 0, size = 2.8, colour = "#B2182B") +
  
  scale_fill_manual(values = cols_env, name = "Environment") +
  scale_shape_manual(values = c(J1 = 21, J3 = 24, J4 = 22), name = "Site") +
  scale_y_continuous(
    labels = percent_format(accuracy = 1),
    limits = c(0, NA),
    expand = expansion(mult = c(0.02, 0.06))
  ) +
  labs(
    title    = "5\u2032 C\u2192T damage at position 1 \u2014 genus level",
    subtitle = paste0(
      "Fill = environment; shape = site; boxplots = per-environment distribution; ",
      "dash = genus median\n",
      "Faded: <200 Kraken2 reads (unreliable)"
    ),
    x       = NULL,
    y       = "C\u2192T at position 1 (%)",
    caption = paste0(
      "n = ", nrow(focal_dmg_base),
      " sample\u00d7taxid observations across ",
      n_distinct(focal_dmg_base$genus), " genera.\n",
      if (length(taxa_no_damage_focal) > 0)
        paste0("Excluded (no damage data): ",
               paste(taxa_no_damage_focal, collapse = ", "), ".")
      else
        "All focal genera had damage data."
    )
  ) +
  theme_dmg +
  guides(
    fill  = guide_legend(override.aes = list(shape = 21, colour = "black", size = 3)),
    shape = guide_legend(override.aes = list(fill = "grey70", colour = "black", size = 3))
  )

save_panel(p_focal_genus, "FigS_damage_focal_genus", w = 7, h = 4.5)

# ── FIGURE 2: TAXID (species) LEVEL ──────────────────────────────────────────
# Order taxids within genus by median damage; genus blocks by genus median
focal_taxid_order <- focal_dmg_base %>%
  group_by(genus, taxid, species) %>%
  summarise(med = median(ct_5p_pos1, na.rm = TRUE), .groups = "drop") %>%
  left_join(
    focal_dmg_base %>%
      group_by(genus) %>%
      summarise(genus_med = median(ct_5p_pos1, na.rm = TRUE), .groups = "drop"),
    by = "genus"
  ) %>%
  arrange(desc(genus_med), genus, desc(med)) %>%
  mutate(label = paste0(stringr::str_trunc(species, 28), "\n[", taxid, "]"))

plot_data_focal_taxid <- focal_dmg_base %>%
  left_join(focal_taxid_order %>% select(taxid, label), by = "taxid") %>%
  mutate(label_f = factor(label, levels = focal_taxid_order$label))

# Genus shading blocks
focal_genus_blocks <- focal_taxid_order %>%
  mutate(x_pos = seq_len(n())) %>%
  group_by(genus) %>%
  summarise(
    xmin  = min(x_pos) - 0.5,
    xmax  = max(x_pos) + 0.5,
    shade = cur_group_id() %% 2 == 0,
    .groups = "drop"
  )

env_med_taxid <- plot_data_focal_taxid %>%
  group_by(label_f, EnvironmentCombined) %>%
  summarise(env_median = median(ct_5p_pos1, na.rm = TRUE), .groups = "drop")


p_focal_taxid <- ggplot(plot_data_focal_taxid,
                        aes(x = label_f, y = ct_5p_pos1)) +
  # Genus shading blocks — must be first layer
  geom_rect(data = focal_genus_blocks %>% filter(shade),
            aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf),
            inherit.aes = FALSE,
            fill = "grey96", colour = NA) +
  
  geom_hline(yintercept = 0.05, linetype = "dashed",
             colour = "grey50", linewidth = 0.5) +
  geom_hline(yintercept = 0.10, linetype = "dashed",
             colour = "#B2182B", linewidth = 0.5) +
  
  # Boxplot per environment per taxid
  geom_boxplot(
    aes(fill  = EnvironmentCombined,
        group = interaction(label_f, EnvironmentCombined)),
    outlier.shape = NA,
    alpha     = 0.45,
    linewidth = 0.35,
    width     = 0.65,
    colour    = "grey30",
    position  = position_dodge(width = 0.75)
  ) +
  
  # Jitter aligned to boxplots
  geom_point(
    aes(fill  = EnvironmentCombined,
        shape = Site_clean,
        alpha = dot_alpha,
        group = EnvironmentCombined),
    colour   = "black",
    stroke   = 0.45,
    size     = 2.0,
    position = position_jitterdodge(jitter.width = 0.12, dodge.width = 0.75)
  ) +
  scale_alpha_identity(guide = "none") +
  
  # Genus label annotations at top of each shading block
  annotate("text",
           x        = (focal_genus_blocks$xmin + focal_genus_blocks$xmax) / 2,
           y        = Inf,
           label    = focal_genus_blocks$genus,
           vjust    = 1.5,
           size     = 2.8,
           fontface = "italic",
           colour   = "grey30") +
  
  scale_fill_manual(values = cols_env, name = "Environment") +
  scale_shape_manual(values = c(J1 = 21, J3 = 24, J4 = 22), name = "Site") +
  scale_y_continuous(
    labels = percent_format(accuracy = 1),
    limits = c(0, NA),
    expand = expansion(mult = c(0.02, 0.10))   # extra top margin for genus labels
  ) +
  labs(
    title    = "5\u2032 C\u2192T damage at position 1 \u2014 species (taxid) level",
    subtitle = paste0(
      "Fill = environment; shape = site; boxplots = per-environment distribution\n",
      "Grey shading groups taxids by genus.  Faded: <200 reads."
    ),
    x       = NULL,
    y       = "C\u2192T at position 1 (%)",
    caption = paste0(
      "n = ", nrow(plot_data_focal_taxid),
      " sample\u00d7taxid observations across ",
      n_distinct(plot_data_focal_taxid$taxid), " taxids (",
      n_distinct(plot_data_focal_taxid$genus), " genera).\n",
      if (length(taxa_no_damage_focal) > 0)
        paste0("Excluded (no damage data): ",
               paste(taxa_no_damage_focal, collapse = ", "), ".")
      else
        "All focal genera had species-level damage data."
    )
  ) +
  theme_dmg +
  theme(axis.text.x = element_text(size = 9, angle = 40, hjust = 1,
                                   face = "plain")) +
  guides(
    fill  = guide_legend(override.aes = list(shape = 21, colour = "black", size = 3)),
    shape = guide_legend(override.aes = list(fill = "grey70", colour = "black", size = 3))
  )

save_panel(p_focal_taxid, "FigS_damage_focal_taxid", w = 10, h = 5.5)

# =============================================================================
# 13. Key numbers for Results text
# =============================================================================
cat("\n=== KEY NUMBERS FOR RESULTS TEXT ===\n")

# damage_annotated is the correct object (per sample x taxid, all domains)
# filter to Bacteria + Archaea for reportable numbers
dmg_prok <- damage_annotated %>%
  filter(domain %in% c("Bacteria", "Archaea"), !is.na(ct_5p_pos1))

cat(sprintf("Total sample x taxid pairs (prokaryotes):  %d\n",   nrow(dmg_prok)))
cat(sprintf("Unique samples with damage data:           %d\n",   n_distinct(dmg_prok$sample)))
cat(sprintf("Unique genera with damage data:            %d\n",   n_distinct(dmg_prok$genus)))
cat(sprintf("Pairs >=5%% 5' C->T:   %d (%.1f%%)\n",
            sum(dmg_prok$ct_5p_pos1 >= 0.05),
            mean(dmg_prok$ct_5p_pos1 >= 0.05) * 100))
cat(sprintf("Pairs >=10%% 5' C->T:  %d (%.1f%%)\n",
            sum(dmg_prok$ct_5p_pos1 >= 0.10),
            mean(dmg_prok$ct_5p_pos1 >= 0.10) * 100))
cat(sprintf("Median 5' C->T:        %.1f%%\n",
            median(dmg_prok$ct_5p_pos1) * 100))

cat(sprintf("\nFocal genera (n=%d): %s\n",
            length(focal_genera),
            paste(focal_genera, collapse = ", ")))
cat(sprintf("Focal genera with damage data: %d / %d\n",
            sum(focal_genera %in% unique(damage_genus_all$genus)),
            length(focal_genera)))
cat(sprintf("Focal genera >=5%% median C->T:  %d / %d\n",
            sum(dmg_focal_summary$median_ct >= 0.05, na.rm = TRUE),
            nrow(dmg_focal_summary)))
cat(sprintf("Focal genera >=10%% median C->T: %d / %d\n",
            sum(dmg_focal_summary$median_ct >= 0.10, na.rm = TRUE),
            nrow(dmg_focal_summary)))


tab_S13 <- dmg_focal_summary %>%
  dplyr::select(
    genus,
    direction,
    n,
    median_ct,
    pct_ge5,
    pct_ge10,
    median_ga,
    auth_level,
    med_rho
  ) %>%
  dplyr::arrange(direction, med_rho)

readr::write_csv(tab_S13, file.path(out_tab, "Table_S13_focal_genera_damage_summary.csv"))

tab_S15 <- damage_genus_all %>%
  dplyr::filter(domain %in% c("Bacteria", "Archaea")) %>%
  dplyr::mutate(
    passes_genus_threshold = total_reads >= 200 &
      ct_pos1_wmean >= 0.05 & ga_pos1_wmean >= 0.03
  ) %>%
  dplyr::select(
    sample,
    Site_clean,
    EnvironmentCombined,
    depth_mid_cm,
    genus,
    total_reads,
    ct_pos1_wmean,
    ga_pos1_wmean,
    auth_tier,
    passes_genus_threshold
  )

readr::write_csv(tab_S15, file.path(out_tab, "Table_S15_genus_level_damage_and_thresholds.csv"))

# =============================================================================
# 14. Session snapshot — objects + session info
# =============================================================================
snap_dir <- file.path(base_dir, "manuscript_final", "snapshots")
dir.create(snap_dir, recursive = TRUE, showWarnings = FALSE)

snap_tag  <- format(Sys.time(), "%Y%m%d_%H%M")
snap_file <- file.path(snap_dir, paste0("damage_analysis_snapshot_", snap_tag, ".RData"))

# Save only the objects needed to reproduce all figures downstream
# Do NOT save large raw matrices (K_species, reads_per_taxid_long) — regenerate from files
save(
  # Core damage objects
  damage_annotated,
  damage_genus_all,
  dmg_focal_summary,
  # Lookup tables
  taxid_lookup,
  species_lookup,
  focal_genera,
  focal_meta,
  # Auth colour scale
  auth_cols,
  # Shared theme + colour vectors
  theme_fig1,
  cols_env,
  cols_site,
  env_order,
  file = snap_file
)

# Also write session info as text for reproducibility record
writeLines(
  capture.output(sessionInfo()),
  file.path(snap_dir, paste0("sessionInfo_", snap_tag, ".txt"))
)

# =============================================================================
# Tier 2 ecology: damage-authenticated subset of the 158 strict-set genera
# Bridges Tier 1 (unauthenticated 158-genus matrix) and Tier 3 (4 genome
# candidates). Asks: does the depth/environment signal survive when we
# restrict the community matrix to genera with damage authentication evidence?
# =============================================================================

# -----------------------------------------------------------------------------
# 1. Damage-authentication call at GENUS level
#    A genus is authenticated if at least one (sample × taxid) in that genus
#    passes the Methods criteria: reads >= 200, ct >= 5%, ga >= 3%.
# -----------------------------------------------------------------------------

reads_per_taxid_long <- K_species %>%
  mutate(taxonomy_id = as.character(taxonomy_id)) %>%
  select(taxid = taxonomy_id, all_of(sample_cols)) %>%
  pivot_longer(cols      = all_of(sample_cols),
               names_to  = "sample",
               values_to = "reads") %>%
  mutate(sample = str_extract(sample, "^SRR\\d+")) %>%   # <<< ADD THIS LINE
  filter(!is.na(reads), reads > 0)

damage_annotated %>%
  left_join(reads_per_taxid_long, by = c("sample", "taxid")) %>%
  summarise(
    n_total      = n(),
    n_with_reads = sum(!is.na(reads)),
    pct_matched  = round(mean(!is.na(reads)) * 100, 1),
    median_reads = median(reads, na.rm = TRUE),
    p25_reads    = quantile(reads, 0.25, na.rm = TRUE),
    p75_reads    = quantile(reads, 0.75, na.rm = TRUE)
  )

#   n_total n_with_reads pct_matched median_reads p25_reads p75_reads
# <int>        <int>       <dbl>        <dbl>     <dbl>     <dbl>
#   1    1333         1331        99.8          572      256.     1412.

auth_taxid <- damage_annotated %>%
  filter(!is.na(genus), genus != "",
         domain %in% c("Bacteria", "Archaea")) %>%
  left_join(reads_per_taxid_long, by = c("sample", "taxid")) %>%
  mutate(
    reads           = replace_na(reads, 0L),
    auth_taxid_pass = reads >= 200 &
      ct_5p_pos1 >= 0.05 &
      ga_3p_pos1 >= 0.03
  )

cat("\n=== Per-taxid authentication breakdown ===\n")
auth_taxid %>%
  summarise(
    n_pairs            = n(),
    pct_pass_reads     = round(mean(reads >= 200) * 100, 1),
    pct_pass_ct        = round(mean(ct_5p_pos1 >= 0.05) * 100, 1),
    pct_pass_ga        = round(mean(ga_3p_pos1 >= 0.03) * 100, 1),
    pct_pass_all_three = round(mean(auth_taxid_pass) * 100, 1)
  ) %>% print()

damage_auth_summary <- auth_taxid %>%
  group_by(genus) %>%
  summarise(
    n_pairs_total        = n(),
    n_pairs_auth         = sum(auth_taxid_pass, na.rm = TRUE),
    n_samples_auth       = n_distinct(sample[auth_taxid_pass]),
    n_taxids_auth        = n_distinct(taxid[auth_taxid_pass]),
    median_ct_auth       = median(ct_5p_pos1[auth_taxid_pass], na.rm = TRUE),
    median_ga_auth       = median(ga_3p_pos1[auth_taxid_pass], na.rm = TRUE),
    damage_authenticated = n_pairs_auth >= 1,
    .groups = "drop"
  )

cat("\n=== Genera with damage authentication ===\n")
cat("  total genera in compmap panel :", nrow(damage_auth_summary), "\n")
cat("  damage-authenticated genera   :", sum(damage_auth_summary$damage_authenticated), "\n")

# -----------------------------------------------------------------------------
# 2. Intersection with the 158 strict-set genera
# -----------------------------------------------------------------------------
strict_158_genera <- unique(prok_clean$taxon)

auth_genera <- damage_auth_summary %>%
  filter(damage_authenticated) %>%
  pull(genus)

intersection      <- intersect(strict_158_genera, auth_genera)
not_authenticated <- setdiff(strict_158_genera, auth_genera)
no_compmap        <- setdiff(strict_158_genera, damage_auth_summary$genus)

cat("Strict-set genera:", length(strict_158_genera), "\n")
cat("  with damage auth:", length(intersection), "\n")
cat("  strict but no auth:", length(not_authenticated), "\n")
cat("  strict but no competitive-mapping record:", length(no_compmap), "\n")

cat("\n=== 158 strict-set genera — authentication status ===\n")
cat("  damage-authenticated in >=1 sample :", length(intersection), "/",
    length(strict_158_genera), "\n")
cat("  in compmap panel but not auth      :",
    length(setdiff(not_authenticated, no_compmap)), "\n")
cat("  absent from compmap panel entirely :", length(no_compmap), "\n")

auth_status_158 <- tibble(genus = strict_158_genera) %>%
  left_join(damage_auth_summary, by = "genus") %>%
  mutate(
    in_compmap           = !is.na(n_pairs_total),
    damage_authenticated = replace_na(damage_authenticated, FALSE),
    in_focal             = genus %in% focal_genera
  ) %>%
  arrange(desc(damage_authenticated), desc(n_pairs_auth))



sulphur_check <- auth_taxid %>%
    filter(genus %in% c("Desulfosarcina", "Sulfuriferula")) %>%
    group_by(genus, EnvironmentCombined) %>%
    summarise(
      n_samples         = n(),
      n_authenticated   = sum(auth_taxid_pass, na.rm = TRUE),
      pct_authenticated = round(100 * mean(auth_taxid_pass, na.rm = TRUE), 1),
      .groups = "drop"
    ) %>%
    arrange(genus, EnvironmentCombined)
  
print(sulphur_check)
  

  
  
  