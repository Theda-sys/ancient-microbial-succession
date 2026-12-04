# =============================================================================
# Authenticated genus community analyses (S10a–S10e)
# Inputs from PART 21: X_rel_auth, meta_mod, auth_genera_in_X
# Distance metric: Bray-Curtis on relative abundance (auth_rel) — matches S7 Tier-1
# p-values: BOTH conventions reported (two-sided mean|.|  and one-sided +1)
# =============================================================================
base_dir <- normalizePath("~/Documents/UiO/Stickelbacks", mustWork = TRUE)
out_fig  <- "revision_analyses/ouput_marginal" 
out_tab  <- "revision_analyses/ouput_marginal"
out_rds  <- "revision_analyses/ouput_marginal"

suppressPackageStartupMessages({ library(tidyverse); library(vegan); library(permute) })

stopifnot(exists("X_rel_auth"), exists("meta_mod"), exists("auth_genera_in_X"))

# ---- Prevalence filter + alignment (carried from your PART 23 header) -------
prev_auth <- colSums(X_rel_auth > 0)
auth_rel  <- X_rel_auth[, prev_auth >= 3, drop = FALSE]
cat(sprintf("After prevalence filter (>=3 samples): %d genera retained\n", ncol(auth_rel)))

meta_auth <- meta_mod %>%
  filter(sample %in% rownames(auth_rel)) %>%
  arrange(match(sample, rownames(auth_rel)))
stopifnot(identical(rownames(auth_rel), meta_auth$sample))

auth_hell    <- decostand(auth_rel, "hellinger")          # for dbRDA only
bc_full_auth <- as.matrix(vegdist(auth_rel, method = "bray"))   # ALL distance work
env_order    <- c("Marine", "Transient", "Freshwater")

# ---- Helper: report BOTH p-value conventions --------------------------------
perm_pvals <- function(perm_r, obs_r) {
  c(
    p_two_sided = mean(abs(perm_r) >= abs(obs_r)),            # sediment/MAG style
    p_one_sided = (sum(perm_r >= obs_r) + 1) / (length(perm_r) + 1)  # KO style
  )
}

# =============================================================================
# S10a — Partial dbRDA (all samples): BC ~ Environment + depth | Site
# =============================================================================
D_bc_auth <- vegdist(auth_rel, method = "bray")
stopifnot(identical(labels(D_bc_auth), meta_auth$sample))

set.seed(1)
cap_auth  <- capscale(D_bc_auth ~ EnvironmentCombined + depth_mid_cm + Condition(Site_clean),
                      data = meta_auth, sqrt.dist = TRUE)
cap_overall_auth <- anova(cap_auth, permutations = 9999)
cap_terms_auth   <- anova(cap_auth, by = "terms", permutations = 9999)
cap_axis_auth    <- anova(cap_auth, by = "axis",  permutations = 9999)

r2_env_auth   <- cap_terms_auth["EnvironmentCombined", "SumOfSqs"] / cap_auth$tot.chi
r2_depth_auth <- cap_terms_auth["depth_mid_cm",        "SumOfSqs"] / cap_auth$tot.chi

cat("\n== S6a Auth-genus partial dbRDA ==\n")
print(cap_terms_auth)
cat(sprintf("Environment R2: %.3f (%.1f%%)\nDepth       R2: %.3f (%.1f%%)\n",
            r2_env_auth, r2_env_auth*100, r2_depth_auth, r2_depth_auth*100))

write_csv(as.data.frame(cap_overall_auth) %>% rownames_to_column("term"),
          file.path(out_tab, "S10a_auth_dbRDA_overall.csv"))
write_csv(as.data.frame(cap_terms_auth)   %>% rownames_to_column("term"),
          file.path(out_tab, "S10a_auth_dbRDA_terms.csv"))
write_csv(as.data.frame(cap_axis_auth)    %>% rownames_to_column("axis"),
          file.path(out_tab, "S10a_auth_dbRDA_axis.csv"))

# =============================================================================
# S10b — PERMANOVA within Transient (depth + Site, by = "terms")
# =============================================================================
trans_auth <- meta_auth %>% filter(EnvironmentCombined == "Transient")

set.seed(1)
perm_trans_auth <- adonis2(
  vegdist(auth_rel[trans_auth$sample, , drop = FALSE], method = "bray") ~
    depth_mid_cm + Site_clean,
  data = trans_auth, permutations = 9999, by = "terms"
)

set.seed(42)
perm_trans_auth_margin <- adonis2(
  vegdist(auth_rel[trans_auth$sample, , drop = FALSE], method = "bray") ~
    depth_mid_cm + Site_clean,
  data = trans_auth, permutations = 9999, by = "margin"
)
print(perm_trans_auth_margin)
cat("\n== S6b Auth PERMANOVA (Transient) ==\n"); print(perm_trans_auth)
cat(sprintf("R2(depth)=%.3f p=%.4f | R2(site)=%.3f p=%.4f\n",
            perm_trans_auth["depth_mid_cm","R2"], perm_trans_auth["depth_mid_cm","Pr(>F)"],
            perm_trans_auth["Site_clean","R2"],   perm_trans_auth["Site_clean","Pr(>F)"]))
write_csv(as.data.frame(perm_trans_auth) %>% rownames_to_column("term"),
          file.path(out_tab, "S10b_auth_PERMANOVA_Transient.csv"))


write_csv(as.data.frame(perm_trans_auth_margin) %>% rownames_to_column("term"),
          file.path(out_tab, "S10bb_auth_PERMANOVA_Transient_perm_trans_auth_margin.csv"))



# =============================================================================
# S10c — Within-site stratified Mantel (depth shuffled within site blocks)
# =============================================================================
sites_vec_auth <- unique(trans_auth$Site_clean)

within_site_pairs_auth <- do.call(rbind, lapply(sites_vec_auth, function(s) {
  samp_s <- trans_auth$sample[trans_auth$Site_clean == s]
  if (length(samp_s) < 2) return(NULL)
  idx <- combn(seq_along(samp_s), 2)
  s1  <- samp_s[idx[1, ]]; s2 <- samp_s[idx[2, ]]
  data.frame(
    site       = s, s1 = s1, s2 = s2,
    bc_dist    = mapply(function(a, b) bc_full_auth[a, b], s1, s2),
    depth_dist = abs(trans_auth$depth_mid_cm[match(s1, trans_auth$sample)] -
                       trans_auth$depth_mid_cm[match(s2, trans_auth$sample)]),
    stringsAsFactors = FALSE
  )
}))
cat(sprintf("\n== S6c Auth within-site pairs: %d ==\n", nrow(within_site_pairs_auth)))
print(within_site_pairs_auth %>% count(site))

obs_r_auth <- cor(within_site_pairs_auth$depth_dist,
                  within_site_pairs_auth$bc_dist, method = "spearman")

set.seed(1)
n_perm <- 9999
perm_r_auth <- replicate(n_perm, {
  pd <- ave(within_site_pairs_auth$depth_dist, within_site_pairs_auth$site,
            FUN = function(x) sample(x))
  cor(pd, within_site_pairs_auth$bc_dist, method = "spearman")
})
pv_auth <- perm_pvals(perm_r_auth, obs_r_auth)

cat(sprintf("Observed Spearman r: %.4f\n  p (two-sided)= %.4f\n  p (one-sided +1)= %.4f\n",
            obs_r_auth, pv_auth["p_two_sided"], pv_auth["p_one_sided"]))

write_csv(
  tibble(test = "within_site_stratified_mantel_AUTH",
         r = obs_r_auth,
         p_two_sided = pv_auth["p_two_sided"],
         p_one_sided = pv_auth["p_one_sided"],
         permutations = n_perm, n_pairs = nrow(within_site_pairs_auth),
         note = "depth permuted within site blocks; BC on auth_rel"),
  file.path(out_tab, "S10c_auth_Mantel_withinSite_stratified.csv")
)

# =============================================================================
# S10d — Per-site Spearman (depth-dist vs BC-dist)
# =============================================================================
site_cors_auth <- within_site_pairs_auth %>%
  group_by(site) %>%
  summarise(
    n_pairs    = n(),
    r_spearman = cor(depth_dist, bc_dist, method = "spearman"),
    p_value    = tryCatch(cor.test(depth_dist, bc_dist, method = "spearman",
                                   exact = FALSE)$p.value, error = function(e) NA_real_),
    .groups = "drop"
  )
cat("\n== S6d Auth per-site Spearman ==\n"); print(as.data.frame(site_cors_auth), digits = 3)
write_csv(site_cors_auth, file.path(out_tab, "S10d_auth_Mantel_withinSite_perSite.csv"))

# =============================================================================
# S10e — Centroid succession: within-site mean BC to Marine / Freshwater refs
# =============================================================================
get_refs <- function(env_label, site_val) {
  meta_auth$sample[meta_auth$EnvironmentCombined == env_label &
                     meta_auth$Site_clean == site_val]
}

dist_corrected_auth <- lapply(seq_len(nrow(trans_auth)), function(i) {
  s    <- trans_auth$sample[i]; site <- as.character(trans_auth$Site_clean[i])
  rm <- get_refs("Marine", site);     d_mar <- if (length(rm)) mean(bc_full_auth[s, rm]) else NA_real_
  rf <- get_refs("Freshwater", site); d_fw  <- if (length(rf)) mean(bc_full_auth[s, rf]) else NA_real_
  mar_frac <- if (!is.na(d_mar) && !is.na(d_fw)) (1 - d_mar) / ((1 - d_mar) + (1 - d_fw)) else NA_real_
  data.frame(sample = s, Site_clean = site, depth_mid_cm = trans_auth$depth_mid_cm[i],
             mean_bc_marine = round(d_mar,3), mean_bc_fresh = round(d_fw,3),
             marine_fraction = round(mar_frac,3), has_marine_ref = !is.na(d_mar))
}) %>% bind_rows()

corrected_site_cor_auth <- dist_corrected_auth %>%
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
cat("\n== S6e Auth centroid succession (within-site) ==\n")
print(as.data.frame(corrected_site_cor_auth))

# J1 fallback: no Marine reference -> FW distance vs depth only
j1_auth <- dist_corrected_auth %>% filter(Site_clean == "J1")
ct_j1_auth <- if (nrow(j1_auth) >= 3)
  suppressWarnings(cor.test(j1_auth$mean_bc_fresh, j1_auth$depth_mid_cm,
                            method = "spearman", exact = FALSE)) else NULL
if (!is.null(ct_j1_auth))
  cat(sprintf("J1 FW dist vs depth: rho=%.3f, p=%.4f (n=%d)\n",
              ct_j1_auth$estimate, ct_j1_auth$p.value, nrow(j1_auth)))

write_csv(dist_corrected_auth,      file.path(out_tab, "S10e_auth_DistToCentroids.csv"))
write_csv(corrected_site_cor_auth,  file.path(out_tab, "S10e_auth_CentroidCorrelation_withinSite.csv"))

cat("\nPART 23 (S10a–S10e) complete. Tables written to TAB_DIR.\n")

# =============================================================================
# MAG BACKMAP — Supplementary Tables S15a–S15e
# Mirrors the genus PART 23 (S6a–S6e) pipeline exactly.
#
# DESIGN DECISIONS (locked):
#   - Distance: Bray–Curtis on RELATIVE ABUNDANCE (mag_rel) EVERYWHERE.
#       * dbRDA uses capscale(D_bc ~ ..., sqrt.dist = TRUE)  (BC not fully Euclidean)
#       * Mantel + centroid distances use the SAME bc_full_mag
#       -> no internal metric split, comparable to genera S10.
#   - PERMANOVA: by = "margin" (Type III), matches genera S10b.
#   - p-values: BOTH conventions reported side by side (two-sided / one-sided +1).
#   - Permutation: explicit within-site loop (not ave()), set.seed(42).
#   - NO KO code. NO Hellinger anywhere except an optional commented block.
#
# Inputs expected to already exist (from Sections 2–3 of your backmap script):
#   mag_mat_rpm  : matrix, samples (sample_dup rownames) × MAGs, RPM values
#   meta         : data.frame aligned to rownames(mag_mat_rpm), containing
#                  sample_dup, environment (factor), site (factor), depth_cm
#   env_order    : c("Marine","Transient","Freshwater")
#   cols_env, cols_site, TAB_DIR  (palettes + output dir)
# =============================================================================
suppressPackageStartupMessages({
  library(tidyverse); library(vegan); library(permute)
})

stopifnot(exists("mag_mat_rpm"), exists("meta"), exists("env_order"))
set.seed(42)

# ---- 0. Relative abundance + alignment --------------------------------------
# Convert RPM to relative abundance so distances are parallel to genera auth_rel.
libsize  <- rowSums(mag_mat_rpm)
stopifnot(all(libsize > 0))
mag_rel  <- sweep(mag_mat_rpm, 1, libsize, "/")

# Re-affirm metadata alignment (defensive — same pattern as genera)
stopifnot(identical(rownames(mag_rel), meta$sample_dup))
stopifnot(all(meta$sample_dup %in% rownames(mag_rel)))

bc_full_mag <- as.matrix(vegdist(mag_rel, method = "bray"))   # ALL distance work
cat(sprintf("MAG matrix: %d samples × %d MAGs (relative abundance, BC)\n",
            nrow(mag_rel), ncol(mag_rel)))

# ---- Helper: report BOTH p-value conventions (identical to genera) ----------
perm_pvals <- function(perm_r, obs_r) {
  c(
    p_two_sided = mean(abs(perm_r) >= abs(obs_r)),                 # sediment/MAG style
    p_one_sided = (sum(perm_r >= obs_r) + 1) / (length(perm_r) + 1) # KO style
  )
}

# =============================================================================
# S15a — Partial dbRDA (all samples): BC ~ Environment + depth | Site
# =============================================================================
D_bc_mag <- vegdist(mag_rel, method = "bray")
stopifnot(identical(labels(D_bc_mag), meta$sample_dup))

set.seed(42)
cap_mag <- capscale(
  D_bc_mag ~ environment + depth_cm + Condition(site),
  data = meta, sqrt.dist = TRUE
)
cap_overall_mag <- anova(cap_mag, permutations = 9999)
cap_terms_mag   <- anova(cap_mag, by = "terms", permutations = 9999)

cap_axis_mag    <- anova(cap_mag, by = "axis",  permutations = 9999)

# R² as fraction of TOTAL inertia incl. conditioned (site) component — matches S10a.
r2_env_mag   <- cap_terms_mag["environment", "SumOfSqs"] / cap_mag$tot.chi
r2_depth_mag <- cap_terms_mag["depth_cm",    "SumOfSqs"] / cap_mag$tot.chi

cat("\n== S15a MAG partial dbRDA (BC, sqrt.dist) ==\n")
print(cap_terms_mag)
cat(sprintf("Environment R2: %.3f (%.1f%%)\nDepth       R2: %.3f (%.1f%%)\n",
            r2_env_mag, r2_env_mag*100, r2_depth_mag, r2_depth_mag*100))

write_csv(as.data.frame(cap_overall_mag) %>% rownames_to_column("term"),
          file.path(out_tab, "S15a_MAG_dbRDA_overall.csv"))
write_csv(as.data.frame(cap_terms_mag)   %>% rownames_to_column("term"),
          file.path(out_tab, "S15a_MAG_dbRDA_terms.csv"))
write_csv(as.data.frame(cap_axis_mag)    %>% rownames_to_column("axis"),
          file.path(out_tab, "S15a_MAG_dbRDA_axis.csv"))

# =============================================================================
# S15b — PERMANOVA within Transient (depth + Site, by = "margin")
# =============================================================================
trans_mag <- meta %>% filter(environment == "Transient")

set.seed(42)
perm_trans_mag <- adonis2(
  vegdist(mag_rel[trans_mag$sample_dup, , drop = FALSE], method = "bray") ~
    depth_cm + site,
  data = trans_mag, permutations = 9999, by = "margin"
)
cat("\n== S15b MAG PERMANOVA (Transient, by = margin) ==\n"); print(perm_trans_mag)
cat(sprintf("R2(depth)=%.3f p=%.4f | R2(site)=%.3f p=%.4f\n",
            perm_trans_mag["depth_cm","R2"], perm_trans_mag["depth_cm","Pr(>F)"],
            perm_trans_mag["site","R2"],     perm_trans_mag["site","Pr(>F)"]))
write_csv(as.data.frame(perm_trans_mag) %>% rownames_to_column("term"),
          file.path(out_tab, "S15b_MAG_PERMANOVA_Transient.csv"))

# =============================================================================
# S15c — Within-site stratified Mantel (explicit within-site permutation loop)
# =============================================================================
sites_vec_mag <- unique(trans_mag$site)

within_site_pairs_mag <- do.call(rbind, lapply(sites_vec_mag, function(s) {
  samp_s <- trans_mag$sample_dup[trans_mag$site == s]
  if (length(samp_s) < 2) return(NULL)
  idx <- combn(seq_along(samp_s), 2)
  s1  <- samp_s[idx[1, ]]; s2 <- samp_s[idx[2, ]]
  data.frame(
    site       = as.character(s), s1 = s1, s2 = s2,
    bc_dist    = mapply(function(a, b) bc_full_mag[a, b], s1, s2),
    depth_dist = abs(trans_mag$depth_cm[match(s1, trans_mag$sample_dup)] -
                       trans_mag$depth_cm[match(s2, trans_mag$sample_dup)]),
    stringsAsFactors = FALSE
  )
}))
cat(sprintf("\n== S15c MAG within-site pairs: %d ==\n", nrow(within_site_pairs_mag)))
print(within_site_pairs_mag %>% count(site))

obs_r_mag <- cor(within_site_pairs_mag$depth_dist,
                 within_site_pairs_mag$bc_dist, method = "spearman")

# Explicit within-site permutation (matches S8c KO loop, no ave() ambiguity)
set.seed(42)
n_perm <- 9999
perm_r_mag <- numeric(n_perm)
for (i in seq_len(n_perm)) {
  shuf <- within_site_pairs_mag$depth_dist
  for (s in unique(within_site_pairs_mag$site)) {
    idx_s        <- which(within_site_pairs_mag$site == s)
    shuf[idx_s]  <- sample(shuf[idx_s])
  }
  perm_r_mag[i] <- cor(shuf, within_site_pairs_mag$bc_dist, method = "spearman")
}
pv_mag <- perm_pvals(perm_r_mag, obs_r_mag)

cat(sprintf("Observed Spearman r: %.4f\n  p (two-sided)= %.4f\n  p (one-sided +1)= %.4f\n",
            obs_r_mag, pv_mag["p_two_sided"], pv_mag["p_one_sided"]))

write_csv(
  tibble(test = "within_site_stratified_mantel_MAG",
         r = obs_r_mag,
         p_two_sided = pv_mag["p_two_sided"],
         p_one_sided = pv_mag["p_one_sided"],
         permutations = n_perm, n_pairs = nrow(within_site_pairs_mag),
         note = "depth permuted within site blocks; BC on mag_rel"),
  file.path(out_tab, "S15c_MAG_Mantel_withinSite_stratified.csv")
)

# =============================================================================
# S15d — Per-site Spearman (depth-dist vs BC-dist)
# =============================================================================
site_cors_mag <- within_site_pairs_mag %>%
  group_by(site) %>%
  summarise(
    n_pairs    = n(),
    r_spearman = cor(depth_dist, bc_dist, method = "spearman"),
    p_value    = tryCatch(cor.test(depth_dist, bc_dist, method = "spearman",
                                   exact = FALSE)$p.value, error = function(e) NA_real_),
    .groups = "drop"
  )
cat("\n== S15d MAG per-site Spearman ==\n"); print(as.data.frame(site_cors_mag), digits = 3)
write_csv(site_cors_mag, file.path(out_tab, "S15d_MAG_Mantel_withinSite_perSite.csv"))

# =============================================================================
# S15e — Centroid succession: within-site mean BC to Marine / Freshwater refs
# =============================================================================
get_refs <- function(env_label, site_val) {
  meta$sample_dup[meta$environment == env_label & meta$site == site_val]
}

dist_corrected_mag <- lapply(seq_len(nrow(trans_mag)), function(i) {
  s    <- trans_mag$sample_dup[i]; site <- as.character(trans_mag$site[i])
  rm <- get_refs("Marine", site);     d_mar <- if (length(rm)) mean(bc_full_mag[s, rm]) else NA_real_
  rf <- get_refs("Freshwater", site); d_fw  <- if (length(rf)) mean(bc_full_mag[s, rf]) else NA_real_
  mar_frac <- if (!is.na(d_mar) && !is.na(d_fw)) (1 - d_mar) / ((1 - d_mar) + (1 - d_fw)) else NA_real_
  data.frame(sample = s, site = site, depth_cm = trans_mag$depth_cm[i],
             mean_bc_marine = round(d_mar,3), mean_bc_fresh = round(d_fw,3),
             marine_fraction = round(mar_frac,3), has_marine_ref = !is.na(d_mar))
}) %>% bind_rows()

corrected_site_cor_mag <- dist_corrected_mag %>%
  filter(has_marine_ref) %>%
  group_by(site) %>%
  summarise(
    n            = n(),
    rho_mar_frac = suppressWarnings(cor(marine_fraction, depth_cm, method="spearman", use="complete.obs")),
    p_mar_frac   = suppressWarnings(cor.test(marine_fraction, depth_cm, method="spearman", exact=FALSE)$p.value),
    rho_fresh    = suppressWarnings(cor(mean_bc_fresh, depth_cm, method="spearman", use="complete.obs")),
    p_fresh      = suppressWarnings(cor.test(mean_bc_fresh, depth_cm, method="spearman", exact=FALSE)$p.value),
    .groups = "drop"
  )
cat("\n== S15e MAG centroid succession (within-site) ==\n")
print(as.data.frame(corrected_site_cor_mag))

# J1 fallback: no Marine reference -> FW distance vs depth only
j1_mag <- dist_corrected_mag %>% filter(site == "J1")
ct_j1_mag <- if (nrow(j1_mag) >= 3)
  suppressWarnings(cor.test(j1_mag$mean_bc_fresh, j1_mag$depth_cm,
                            method = "spearman", exact = FALSE)) else NULL
if (!is.null(ct_j1_mag))
  cat(sprintf("J1 FW dist vs depth: rho=%.3f, p=%.4f (n=%d)\n",
              ct_j1_mag$estimate, ct_j1_mag$p.value, nrow(j1_mag)))

write_csv(dist_corrected_mag,     file.path(out_tab, "S15e_MAG_DistToCentroids.csv"))
write_csv(corrected_site_cor_mag, file.path(out_tab, "S15e_MAG_CentroidCorrelation_withinSite.csv"))

cat("\nMAG backmap (S15a–S15e) complete. Tables written to TAB_DIR.\n")


suppressPackageStartupMessages({ library(tidyverse); library(vegan); library(permute) })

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
          file.path(out_tab, "Scomm_a_dbRDA_overall.csv"))
write_csv(as.data.frame(cap_terms)   %>% rownames_to_column("term"),
          file.path(out_tab, "Scomm_a_dbRDA_terms.csv"))
write_csv(as.data.frame(cap_axis)    %>% rownames_to_column("axis"),
          file.path(out_tab, "Scomm_a_dbRDA_axis.csv"))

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
          file.path(out_tab, "Scomm_b_PERMANOVA_Transient.csv"))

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
  file.path(out_tab, "Scomm_c_Mantel_withinSite_stratified.csv")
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
write_csv(site_cors, file.path(out_tab, "Scomm_d_Mantel_withinSite_perSite.csv"))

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

write_csv(dist_corrected,     file.path(out_tab, "Scomm_e_DistToCentroids.csv"))
write_csv(corrected_site_cor, file.path(out_tab, "Scomm_e_CentroidCorrelation_withinSite.csv"))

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
# KO FUNCTIONAL PROFILES (from MAG back-mapping) — Supplementary Tables (a–e)
# Mirrors S6 (community), S10 (auth genera), S15 (MAG) EXACTLY.
# =============================================================================


stopifnot(exists("ko_sample_mat"), exists("meta"), exists("env_order"))
set.seed(42)

# ---- 0. Align + relative abundance + full BC matrix -------------------------
meta_ko <- meta[rownames(ko_sample_mat), ]
stopifnot(identical(rownames(ko_sample_mat), meta_ko$sample_dup))

libsize <- rowSums(ko_sample_mat)
stopifnot(all(libsize > 0))
ko_rel  <- sweep(ko_sample_mat, 1, libsize, "/")

bc_full_ko <- as.matrix(vegdist(ko_rel, method = "bray"))
cat(sprintf("KO matrix: %d samples × %d KOs (relative abundance, BC)\n",
            nrow(ko_rel), ncol(ko_rel)))

perm_pvals <- function(perm_r, obs_r) {
  c(p_two_sided = mean(abs(perm_r) >= abs(obs_r)),
    p_one_sided = (sum(perm_r >= obs_r) + 1) / (length(perm_r) + 1))
}

# =============================================================================
# (a) Partial dbRDA (all samples): BC ~ Environment + depth | Site
# =============================================================================
D_bc_ko <- vegdist(ko_rel, method = "bray")
stopifnot(identical(labels(D_bc_ko), meta_ko$sample_dup))

set.seed(42)
cap_ko       <- capscale(D_bc_ko ~ environment + depth_cm + Condition(site),
                         data = meta_ko, sqrt.dist = TRUE)
cap_overall  <- anova(cap_ko, permutations = 9999)
cap_terms_ko <- anova(cap_ko, by = "terms", permutations = 9999)
cap_axis_ko  <- anova(cap_ko, by = "axis",  permutations = 9999)

r2_env_ko   <- cap_terms_ko["environment", "SumOfSqs"] / cap_ko$tot.chi
r2_depth_ko <- cap_terms_ko["depth_cm",    "SumOfSqs"] / cap_ko$tot.chi

cat("\n== (a) KO partial dbRDA (BC, sqrt.dist) ==\n"); print(cap_terms_ko)
cat(sprintf("Environment R2: %.3f (%.1f%%)\nDepth       R2: %.3f (%.1f%%)\n",
            r2_env_ko, r2_env_ko*100, r2_depth_ko, r2_depth_ko*100))

write_csv(as.data.frame(cap_overall)  %>% rownames_to_column("term"),
          file.path(out_tab, "Sko_a_dbRDA_overall.csv"))
write_csv(as.data.frame(cap_terms_ko) %>% rownames_to_column("term"),
          file.path(out_tab, "Sko_a_dbRDA_terms.csv"))
write_csv(as.data.frame(cap_axis_ko)  %>% rownames_to_column("axis"),
          file.path(out_tab, "Sko_a_dbRDA_axis.csv"))

# =============================================================================
# (b) PERMANOVA within Transient (depth + Site, by = "margin")
# =============================================================================
trans_ko <- meta_ko %>% filter(environment == "Transient")

set.seed(42)
perm_trans_ko <- adonis2(
  vegdist(ko_rel[trans_ko$sample_dup, , drop = FALSE], method = "bray") ~
    depth_cm + site,
  data = trans_ko, permutations = 9999, by = "margin"
)
cat("\n== (b) KO PERMANOVA (Transient, by = margin) ==\n"); print(perm_trans_ko)
cat(sprintf("R2(depth)=%.3f p=%.4f | R2(site)=%.3f p=%.4f\n",
            perm_trans_ko["depth_cm","R2"], perm_trans_ko["depth_cm","Pr(>F)"],
            perm_trans_ko["site","R2"],     perm_trans_ko["site","Pr(>F)"]))
write_csv(as.data.frame(perm_trans_ko) %>% rownames_to_column("term"),
          file.path(out_tab, "Sko_b_PERMANOVA_Transient.csv"))

# =============================================================================
# (c) Within-site stratified Mantel (explicit within-site loop)
# =============================================================================
sites_vec_ko <- unique(trans_ko$site)

within_site_pairs_ko <- do.call(rbind, lapply(sites_vec_ko, function(s) {
  samp_s <- trans_ko$sample_dup[trans_ko$site == s]
  if (length(samp_s) < 2) return(NULL)
  idx <- combn(seq_along(samp_s), 2)
  s1  <- samp_s[idx[1, ]]; s2 <- samp_s[idx[2, ]]
  data.frame(
    site       = as.character(s), s1 = s1, s2 = s2,
    bc_dist    = mapply(function(a, b) bc_full_ko[a, b], s1, s2),
    depth_dist = abs(trans_ko$depth_cm[match(s1, trans_ko$sample_dup)] -
                       trans_ko$depth_cm[match(s2, trans_ko$sample_dup)]),
    stringsAsFactors = FALSE
  )
}))
cat(sprintf("\n== (c) KO within-site pairs: %d ==\n", nrow(within_site_pairs_ko)))
print(within_site_pairs_ko %>% count(site))

obs_r_ko <- cor(within_site_pairs_ko$depth_dist,
                within_site_pairs_ko$bc_dist, method = "spearman")

set.seed(42)
n_perm <- 9999
perm_r_ko <- numeric(n_perm)
for (i in seq_len(n_perm)) {
  shuf <- within_site_pairs_ko$depth_dist
  for (s in unique(within_site_pairs_ko$site)) {
    idx_s       <- which(within_site_pairs_ko$site == s)
    shuf[idx_s] <- sample(shuf[idx_s])
  }
  perm_r_ko[i] <- cor(shuf, within_site_pairs_ko$bc_dist, method = "spearman")
}
pv_ko <- perm_pvals(perm_r_ko, obs_r_ko)
cat(sprintf("Observed Spearman r: %.4f\n  p (two-sided)= %.4f\n  p (one-sided +1)= %.4f\n",
            obs_r_ko, pv_ko["p_two_sided"], pv_ko["p_one_sided"]))

write_csv(
  tibble(test = "within_site_stratified_mantel_KO",
         r = obs_r_ko, p_two_sided = pv_ko["p_two_sided"], p_one_sided = pv_ko["p_one_sided"],
         permutations = n_perm, n_pairs = nrow(within_site_pairs_ko),
         note = "depth permuted within site blocks; BC on ko_rel (functional composition)"),
  file.path(out_tab, "Sko_c_Mantel_withinSite_stratified.csv")
)

# =============================================================================
# (d) Per-site Spearman (depth-dist vs BC-dist)
# =============================================================================
site_cors_ko <- within_site_pairs_ko %>%
  group_by(site) %>%
  summarise(
    n_pairs    = n(),
    r_spearman = cor(depth_dist, bc_dist, method = "spearman"),
    p_value    = tryCatch(cor.test(depth_dist, bc_dist, method = "spearman",
                                   exact = FALSE)$p.value, error = function(e) NA_real_),
    .groups = "drop"
  )
cat("\n== (d) KO per-site Spearman ==\n"); print(as.data.frame(site_cors_ko), digits = 3)
write_csv(site_cors_ko, file.path(out_tab, "Sko_d_Mantel_withinSite_perSite.csv"))

# =============================================================================
# (e) Centroid succession: within-site mean BC to Marine / Freshwater refs
# =============================================================================
get_refs <- function(env_label, site_val) {
  meta_ko$sample_dup[meta_ko$environment == env_label & meta_ko$site == site_val]
}

dist_corrected_ko <- lapply(seq_len(nrow(trans_ko)), function(i) {
  s    <- trans_ko$sample_dup[i]; site <- as.character(trans_ko$site[i])
  rm <- get_refs("Marine", site);     d_mar <- if (length(rm)) mean(bc_full_ko[s, rm]) else NA_real_
  rf <- get_refs("Freshwater", site); d_fw  <- if (length(rf)) mean(bc_full_ko[s, rf]) else NA_real_
  mar_frac <- if (!is.na(d_mar) && !is.na(d_fw)) (1 - d_mar) / ((1 - d_mar) + (1 - d_fw)) else NA_real_
  data.frame(sample = s, site = site, depth_cm = trans_ko$depth_cm[i],
             mean_bc_marine = round(d_mar,3), mean_bc_fresh = round(d_fw,3),
             marine_fraction = round(mar_frac,3), has_marine_ref = !is.na(d_mar))
}) %>% bind_rows()

corrected_site_cor_ko <- dist_corrected_ko %>%
  filter(has_marine_ref) %>%
  group_by(site) %>%
  summarise(
    n            = n(),
    rho_mar_frac = suppressWarnings(cor(marine_fraction, depth_cm, method="spearman", use="complete.obs")),
    p_mar_frac   = suppressWarnings(cor.test(marine_fraction, depth_cm, method="spearman", exact=FALSE)$p.value),
    rho_fresh    = suppressWarnings(cor(mean_bc_fresh, depth_cm, method="spearman", use="complete.obs")),
    p_fresh      = suppressWarnings(cor.test(mean_bc_fresh, depth_cm, method="spearman", exact=FALSE)$p.value),
    .groups = "drop"
  )
cat("\n== (e) KO centroid succession (within-site) ==\n"); print(as.data.frame(corrected_site_cor_ko))

j1_ko <- dist_corrected_ko %>% filter(site == "J1")
ct_j1_ko <- if (nrow(j1_ko) >= 3)
  suppressWarnings(cor.test(j1_ko$mean_bc_fresh, j1_ko$depth_cm,
                            method = "spearman", exact = FALSE)) else NULL
if (!is.null(ct_j1_ko))
  cat(sprintf("J1 FW dist vs depth: rho=%.3f, p=%.4f (n=%d)\n",
              ct_j1_ko$estimate, ct_j1_ko$p.value, nrow(j1_ko)))

write_csv(dist_corrected_ko,     file.path(out_tab, "Sko_e_DistToCentroids.csv"))
write_csv(corrected_site_cor_ko, file.path(out_tab, "Sko_e_CentroidCorrelation_withinSite.csv"))

cat("\nKO functional S-tables (a–e) complete. Written to TAB_DIR.\n")

suppressPackageStartupMessages({ library(ggplot2); library(dplyr) })

# shared core palette — confirm these hex codes match your other panels
core_cols <- c(J1 = "#E69F00", J3 = "#009E73", J4 = "#CC79A7")  # orange / green / pink

# per-core annotation strings from site_cors_ko (the real S18d values)
core_lab <- site_cors_ko %>%
  mutate(lab = sprintf("%s: r=%.2f, p=%.3f (n=%d)", site, r_spearman, p_value, n_pairs)) %>%
  arrange(site)

pooled_lab <- sprintf("Pooled within-site Mantel\nr = %.3f, p = %.4f / %.4f (n=%d pairs, 9999 perms)",
                      obs_r_ko, pv_ko["p_two_sided"], pv_ko["p_one_sided"],
                      nrow(within_site_pairs_ko))

fig5b <- ggplot(within_site_pairs_ko,
                aes(depth_dist, bc_dist, colour = site, fill = site)) +
  geom_point(aes(shape = site), size = 2, alpha = 0.7, stroke = 0.3, colour = "grey30") +
  geom_smooth(method = "lm", se = TRUE, linewidth = 0.8, alpha = 0.15) +
  scale_colour_manual(values = core_cols, name = "core") +
  scale_fill_manual(values = core_cols, name = "core") +
  labs(x = "Depth distance within site (cm)",
       y = "Bray\u2013Curtis dissimilarity") +    # NO "(Hellinger-transformed KO)"
  # per-core stats, top-right, coloured to match cores
  annotate("text", x = Inf, y = Inf, hjust = 1.02, vjust = seq(1.4, 4.0, length.out = 3),
           label = core_lab$lab, colour = core_cols[core_lab$site],
           size = 3, fontface = "italic") +
  # pooled box, bottom
  annotate("label", x = -Inf, y = -Inf, hjust = -0.02, vjust = -0.3,
           label = pooled_lab, size = 2.9, label.size = 0.3,
           fill = "white", colour = "black") +
  scale_shape_manual(
    values = c(J1 = 21, J3 = 24, J4 = 22))+
  theme_bw(base_size = 12) +
  theme(panel.grid.minor = element_blank(),
        axis.text = element_text(size = 12),
        axis.title = element_text(size = 12),
        panel.border = element_rect(colour = "grey70", linewidth = 0.4),
        legend.position = "right")

ggsave("../2551_Figures/kofam/Figure5B_KO_mantel_relabund.svg", fig5b, width = 4.5, height = 3)
print(fig5b)

RsquareAdj(cap_p)
RsquareAdj(cap_auth)
RsquareAdj(cap_mag)
RsquareAdj(cap_ko)


# marginal adjusted R2 for ENVIRONMENT alone, per tier
# = full-model adjR2  minus  model-without-environment adjR2

adjR2_marginal_env <- function(D, env, depth, site, data) {
  full <- RsquareAdj(capscale(D ~ env + depth + Condition(site), data=data, sqrt.dist=TRUE))$adj.r.squared
  nodep_env <- RsquareAdj(capscale(D ~ depth + Condition(site), data=data, sqrt.dist=TRUE))$adj.r.squared
  full - nodep_env
}

# community 158:
adjR2_marginal_env(D_bc,     meta_mod$EnvironmentCombined, meta_mod$depth_mid_cm, meta_mod$Site_clean, meta_mod)
# authenticated 61:
adjR2_marginal_env(D_bc_auth,     meta_mod$EnvironmentCombined, meta_mod$depth_mid_cm, meta_mod$Site_clean, meta_auth)
# MAG:
adjR2_marginal_env(D_bc_mag, meta$environment,             meta$depth_cm,         meta$site,           meta)
# KO:
adjR2_marginal_env(D_bc_ko,  meta_ko$environment,          meta_ko$depth_cm,      meta_ko$site,        meta_ko)

adjR2_marginal_depth <- function(D, env, depth, site, data) {
  full <- RsquareAdj(capscale(D ~ env + depth + Condition(site), data=data, sqrt.dist=TRUE))$adj.r.squared
  no_depth <- RsquareAdj(capscale(D ~ env + Condition(site), data=data, sqrt.dist=TRUE))$adj.r.squared
  full - no_depth
}

# community 158:
adjR2_marginal_depth(D_bc,     meta_mod$EnvironmentCombined, meta_mod$depth_mid_cm, meta_mod$Site_clean, meta_mod)
# authenticated 61:
adjR2_marginal_depth(D_bc_auth,     meta_mod$EnvironmentCombined, meta_mod$depth_mid_cm, meta_mod$Site_clean, meta_auth)
# MAG:
adjR2_marginal_depth(D_bc_mag, meta$environment,             meta$depth_cm,         meta$site,           meta)
# KO:
adjR2_marginal_depth(D_bc_ko,  meta_ko$environment,          meta_ko$depth_cm,      meta_ko$site,        meta_ko)


cross_res_adjR2 <- tibble::tibble(
  tier          = c("Community_158","Auth_61","MAG_23","KO"),
  n_features    = c(158, 61, 23, NA),
  adjR2_env     = c(0.0807, 0.0758, 0.0586, 0.0325),
  adjR2_depth   = c(0.0861, 0.0989, 0.0273, 0.0200),
  adjR2_whole   = c(0.1799, 0.1988, 0.0802, 0.0485)
)
readr::write_csv(cross_res_adjR2, file.path(out_tab, "S6101518_crossResolution_adjR2.csv"))


# 1. the missing denominator (settles 13.7 vs 9.6)
cap_p$tot.chi

# 2. is the Auth_60 adjusted R2 built on aligned metadata?
identical(meta_mod$sample, meta_auth$sample)
c(nrow_mod = nrow(meta_mod), nrow_auth = nrow(meta_auth))

# 3. capture the adjusted R2 values instead of trusting the hard-coded tibble
adjR2_env   <- c(
  Community_158 = adjR2_marginal_env(D_bc,      meta_mod$EnvironmentCombined, meta_mod$depth_mid_cm, meta_mod$Site_clean, meta_mod),
  MAG_23        = adjR2_marginal_env(D_bc_mag,  meta$environment,             meta$depth_cm,         meta$site,           meta),
  KO            = adjR2_marginal_env(D_bc_ko,   meta_ko$environment,          meta_ko$depth_cm,      meta_ko$site,        meta_ko))
adjR2_depth <- c(
  Community_158 = adjR2_marginal_depth(D_bc,     meta_mod$EnvironmentCombined, meta_mod$depth_mid_cm, meta_mod$Site_clean, meta_mod),
  MAG_23        = adjR2_marginal_depth(D_bc_mag, meta$environment,             meta$depth_cm,         meta$site,           meta),
  KO            = adjR2_marginal_depth(D_bc_ko,  meta_ko$environment,          meta_ko$depth_cm,      meta_ko$site,        meta_ko))
print(round(cbind(adjR2_env, adjR2_depth), 4))



# (a) the denominator for all four tiers — settles the KO 4.4 vs 4.3
tot_chi_tbl <- tibble::tibble(
  tier    = c("Community_158", "Auth_61", "MAG_23", "KO"),
  tot_chi = c(cap_p$tot.chi, cap_auth$tot.chi, cap_mag$tot.chi, cap_ko$tot.chi))
readr::write_csv(tot_chi_tbl, file.path(out_tab, "DIAG_q3_tot_chi_per_tier_as_used.tsv"))

# (b) replace the hard-coded tibble at :938-942 with the computed values,
#     and relabel Auth_60 -> Auth_61


identical(meta_mod$sample, meta_auth$sample)
c(nrow_mod = nrow(meta_mod), nrow_auth = nrow(meta_auth))

adjR2_env <- c(
  Community_158 = adjR2_marginal_env(D_bc,      meta_mod$EnvironmentCombined, meta_mod$depth_mid_cm, meta_mod$Site_clean, meta_mod),
  Auth_61       = adjR2_marginal_env(D_bc_auth, meta_auth$EnvironmentCombined, meta_auth$depth_mid_cm, meta_auth$Site_clean, meta_auth),
  MAG_23        = adjR2_marginal_env(D_bc_mag,  meta$environment,              meta$depth_cm,          meta$site,            meta),
  KO            = adjR2_marginal_env(D_bc_ko,   meta_ko$environment,           meta_ko$depth_cm,       meta_ko$site,         meta_ko))

adjR2_depth <- c(
  Community_158 = adjR2_marginal_depth(D_bc,      meta_mod$EnvironmentCombined, meta_mod$depth_mid_cm, meta_mod$Site_clean, meta_mod),
  Auth_61       = adjR2_marginal_depth(D_bc_auth, meta_auth$EnvironmentCombined, meta_auth$depth_mid_cm, meta_auth$Site_clean, meta_auth),
  MAG_23        = adjR2_marginal_depth(D_bc_mag,  meta$environment,              meta$depth_cm,          meta$site,            meta),
  KO            = adjR2_marginal_depth(D_bc_ko,   meta_ko$environment,           meta_ko$depth_cm,       meta_ko$site,         meta_ko))

print(round(cbind(adjR2_env, adjR2_depth), 4))
