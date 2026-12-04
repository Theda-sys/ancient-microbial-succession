# =============================================================================
# 08_KO_normalisation_diagnostic.R
#
# PURPOSE
#   Test whether the MAG-weighted functional results that were computed on the
#   RAW matrix (ko_sample_mat) are driven by per-sample total MAG read
#   recruitment rather than by functional change. Answers Reviewer #2 major 3
#   (how were MAG abundance, completeness and gene abundance accounted for)
#   and major 4 (all 72 pathways positive with depth).
#
# REQUIRES
#   04_BackMapFunctions.R must have been run first, in the same session.
#   This script reads objects from memory and does NOT rebuild them:
#     ko_sample_mat   samples x KO, MAG-weighted RPM        (RAW)
#     ko_mat_density  MAG x KO, KO per kb of genome         (density)
#     mag_mat_rpm     samples x MAG, MAG abundance in RPM
#     common_mags     MAGs shared between the two matrices
#     meta            sample metadata (sample_dup, site, environment, depth_cm)
#     env_order       factor level order for environment
# =============================================================================

suppressPackageStartupMessages({
  library(tidyverse); library(data.table)
})

# =============================================================================
# 0. EDIT HERE - every setting this script uses
# =============================================================================

## Where the manifest with CheckM2 completeness lives (single source of truth
## for anything per-MAG; do not substitute another table)
manifest_path <- "ncbi_resubmission/MAG23_manifest_as_used.tsv"

out_tab       <- "ouput_q1_check"
out_fig       <- "ouput_q1_check_figures"

## Which environment is the "transitional" one, for the curated-panel re-test
transient_lab <- "Transient"
cor_method    <- "spearman"

## Multiple-testing method, matching the rest of the project
padj_method   <- "BH"

## How strong a total-vs-depth association counts as "this matters".
rho_concern   <- 0.40   # |rho| above this means raw-matrix results are suspect

cat("=== 08_KO_normalisation_diagnostic.R settings as used ===\n")
cat("  manifest     :", manifest_path, "\n")
cat("  out_tab      :", out_tab, "\n")
cat("  out_fig      :", out_fig, "\n")
cat("  cor_method   :", cor_method, "\n")
cat("  padj_method  :", padj_method, "\n")
cat("  rho_concern  :", rho_concern, "\n\n")

# =============================================================================
# 1. Guards - fail loudly rather than silently rebuilding something different
# =============================================================================

needed <- c("ko_sample_mat", "ko_mat_density", "mag_mat_rpm",
            "common_mags", "meta", "env_order")
missing <- needed[!vapply(needed, exists, logical(1))]
if (length(missing))
  stop("Run 04_BackMapFunctions.R first. Missing: ", paste(missing, collapse = ", "))

if (!dir.exists(out_tab)) dir.create(out_tab, recursive = TRUE)
if (!dir.exists(out_fig)) dir.create(out_fig, recursive = TRUE)

manifest <- fread(path.expand(manifest_path), sep = "\t", data.table = FALSE)
if (nrow(manifest) != 23)
  stop("Manifest should have 23 rows, has ", nrow(manifest))

theme_diag <- theme_bw(base_size = 11) +
  theme(panel.grid.minor = element_blank(),
        strip.background = element_rect(fill = "grey95", colour = NA))

save_diag <- function(p, name, w = 6, h = 4) {
  ggsave(file.path(out_fig, paste0(name, ".svg")), p, width = w, height = h)
  ggsave(file.path(out_fig, paste0(name, ".png")), p, width = w, height = h, dpi = 300)
  cat("  wrote:", file.path(out_fig, paste0(name, ".{svg,png}")), "\n")
}

# =============================================================================
# 2. Per-sample totals - the quantity the raw-matrix results are exposed to
# =============================================================================

mag_rpm_sub <- as.matrix(mag_mat_rpm[, common_mags, drop = FALSE])

sample_totals <- tibble(
  sample_dup   = rownames(ko_sample_mat),
  ko_total     = rowSums(ko_sample_mat),   # what every raw-RPM KO number scales with
  mag_rpm_total = rowSums(mag_rpm_sub)[rownames(ko_sample_mat)]
) %>%
  left_join(
    meta %>% select(sample_dup, site, environment, depth_cm),
    by = "sample_dup"
  ) %>%
  mutate(environment = factor(environment, levels = env_order))

if (any(is.na(sample_totals$depth_cm)))
  stop("Some samples have no depth - check the meta join before trusting anything below.")

cat("== Per-sample totals ==\n")
cat(sprintf("  samples: %d\n", nrow(sample_totals)))
cat(sprintf("  ko_total      range %.3g - %.3g (%.1f-fold)\n",
            min(sample_totals$ko_total), max(sample_totals$ko_total),
            max(sample_totals$ko_total) / min(sample_totals$ko_total)))
cat(sprintf("  mag_rpm_total range %.3g - %.3g (%.1f-fold)\n\n",
            min(sample_totals$mag_rpm_total), max(sample_totals$mag_rpm_total),
            max(sample_totals$mag_rpm_total) / min(sample_totals$mag_rpm_total)))

# =============================================================================
# 3. TEST 1 - does the per-sample total track depth and environment?
# =============================================================================

## 3a. Within each core, separately (depth is only meaningful within a core)
tot_depth_site <- sample_totals %>%
  group_by(site) %>%
  filter(n() >= 4) %>%                      # a rho on 3 points means nothing
  summarise(
    n       = n(),
    rho_ko  = cor(ko_total,      depth_cm, method = cor_method),
    p_ko    = cor.test(ko_total, depth_cm, method = cor_method,
                       exact = FALSE)$p.value,
    rho_mag = cor(mag_rpm_total, depth_cm, method = cor_method),
    p_mag   = cor.test(mag_rpm_total, depth_cm, method = cor_method,
                       exact = FALSE)$p.value,
    .groups = "drop"
  ) %>%
  mutate(
    p_ko_adj  = p.adjust(p_ko,  method = padj_method),
    p_mag_adj = p.adjust(p_mag, method = padj_method),
    concern   = abs(rho_ko) >= rho_concern
  )

cat("== TEST 1a: per-sample total vs depth, within core ==\n")
print(as.data.frame(tot_depth_site), digits = 3)

## 3b. Core-adjusted model on the log scale (totals are strictly positive and
## span an order of magnitude, so log10 is the sane scale here)
lm_total <- lm(log10(ko_total) ~ depth_cm + site, data = sample_totals)
cat("\n== TEST 1b: log10(ko_total) ~ depth + core ==\n")
print(summary(lm_total)$coefficients, digits = 3)

## 3c. Does the total differ between environments?
kw_env <- kruskal.test(ko_total ~ environment, data = sample_totals)
cat("\n== TEST 1c: ko_total by environment (Kruskal-Wallis) ==\n")
print(kw_env)
print(
  sample_totals %>%
    group_by(environment) %>%
    summarise(n = n(),
              median_ko_total = median(ko_total),
              min_ko_total    = min(ko_total),
              max_ko_total    = max(ko_total),
              .groups = "drop") %>%
    as.data.frame(),
  digits = 4
)

pT1 <- ggplot(sample_totals, aes(depth_cm, ko_total, colour = environment)) +
  geom_point(size = 2) +
  geom_smooth(aes(group = 1), method = "lm", se = FALSE,
              colour = "grey40", linewidth = 0.5) +
  facet_wrap(~ site, scales = "free_x") +
  scale_y_log10() +
  labs(x = "Depth (cm)", y = "Total MAG-weighted KO abundance (RPM, log10)",
       colour = "Environment",
       title = "If this slopes, every raw-RPM KO result inherits the slope") +
  theme_diag
save_diag(pT1, "pDIAG_A_total_vs_depth")

# =============================================================================
# 4. TEST 2 - is per-MAG gene density itself completeness-dependent?
# =============================================================================

mag_density <- tibble(
  mag       = rownames(ko_mat_density),
  ko_per_kb = rowSums(ko_mat_density)
) %>%
  filter(mag %in% common_mags)

## Join to CheckM2 completeness. The manifest carries two naming columns;
## try both and stop rather than guess if neither matches.
join_col <- c("bin", "bin_short")[
  c(sum(mag_density$mag %in% manifest$bin),
    sum(mag_density$mag %in% manifest$bin_short)) == max(
      sum(mag_density$mag %in% manifest$bin),
      sum(mag_density$mag %in% manifest$bin_short))][1]

n_matched <- sum(mag_density$mag %in% manifest[[join_col]])
cat(sprintf("\n== TEST 2: joining MAG names via manifest column '%s' - %d / %d matched ==\n",
            join_col, n_matched, nrow(mag_density)))
if (n_matched < nrow(mag_density))
  stop("MAG name join incomplete. Do NOT pair by number - inspect ",
       "setdiff(mag_density$mag, manifest$", join_col, ") and fix the key.")

mag_density <- mag_density %>%
  left_join(
    manifest %>%
      select(mag = all_of(join_col), mag_id,
             checkm2_completeness, checkm2_contamination,
             checkm2_model, scg_completeness),
    by = "mag"
  )

ct_dens <- cor.test(mag_density$ko_per_kb, mag_density$checkm2_completeness,
                    method = cor_method, exact = FALSE)
cat(sprintf("  KO-per-kb vs CheckM2 completeness: rho = %.3f, p = %.3g\n",
            ct_dens$estimate, ct_dens$p.value))
cat("  Interpretation: rho near 0 supports the claim that per-kb density is\n")
cat("  completeness-robust. A clear positive rho means incomplete MAGs carry\n")
cat("  systematically lower apparent gene density and the normalisation leaks.\n")

pT2 <- ggplot(mag_density, aes(checkm2_completeness, ko_per_kb)) +
  geom_point(aes(colour = checkm2_model), size = 2) +
  geom_smooth(method = "lm", se = FALSE, colour = "grey40", linewidth = 0.5) +
  labs(x = "CheckM2 completeness (%)", y = "Total KO per kb",
       colour = "CheckM2 model",
       title = sprintf("rho = %.3f, p = %.3g", ct_dens$estimate, ct_dens$p.value)) +
  theme_diag + theme(legend.position = "bottom")
save_diag(pT2, "pDIAG_B_density_vs_completeness")

# =============================================================================
# 5. TEST 3 - is completeness itself confounded with the gradient?
#    Abundance-weighted mean completeness per sample. If this is flat against
#    depth and environment, completeness bias cannot generate the trend.
# =============================================================================

compl_vec <- mag_density$checkm2_completeness[match(common_mags, mag_density$mag)]
if (any(is.na(compl_vec))) stop("Completeness missing for some MAGs in common_mags.")

w_compl <- as.vector(mag_rpm_sub %*% compl_vec) / rowSums(mag_rpm_sub)

sample_totals <- sample_totals %>%
  mutate(wmean_completeness = w_compl[sample_dup])

compl_depth_site <- sample_totals %>%
  group_by(site) %>%
  filter(n() >= 4) %>%
  summarise(
    n   = n(),
    rho = cor(wmean_completeness, depth_cm, method = cor_method),
    p   = cor.test(wmean_completeness, depth_cm, method = cor_method,
                   exact = FALSE)$p.value,
    .groups = "drop"
  ) %>%
  mutate(p_adj = p.adjust(p, method = padj_method))

cat("\n== TEST 3: abundance-weighted mean completeness vs depth, within core ==\n")
print(as.data.frame(compl_depth_site), digits = 3)
cat("\n  by environment:\n")
print(
  sample_totals %>%
    group_by(environment) %>%
    summarise(n = n(), median_wmean_compl = median(wmean_completeness),
              .groups = "drop") %>%
    as.data.frame(),
  digits = 4
)

# =============================================================================
# 6. TEST 4 - how much of the "all pathways increase with depth" pattern
#    survives compositional normalisation?
#    Per-KO depth rho computed on RAW vs RELATIVE, within each core.
# =============================================================================

ko_rel_d <- sweep(ko_sample_mat, 1, rowSums(ko_sample_mat), "/")

rho_by_matrix <- map_dfr(unique(sample_totals$site), function(s) {
  samp <- sample_totals$sample_dup[sample_totals$site == s]
  if (length(samp) < 5) return(NULL)
  d    <- sample_totals$depth_cm[match(samp, sample_totals$sample_dup)]
  keep <- apply(ko_sample_mat[samp, , drop = FALSE], 2, function(x) sd(x) > 0)
  tibble(
    site    = s,
    KO      = colnames(ko_sample_mat)[keep],
    rho_raw = apply(ko_sample_mat[samp, keep, drop = FALSE], 2,
                    function(x) cor(x, d, method = cor_method)),
    rho_rel = apply(ko_rel_d[samp, keep, drop = FALSE], 2,
                    function(x) cor(x, d, method = cor_method))
  )
})

dir_summary <- rho_by_matrix %>%
  group_by(site) %>%
  summarise(
    n_KO         = n(),
    pct_pos_raw  = 100 * mean(rho_raw > 0),
    pct_pos_rel  = 100 * mean(rho_rel > 0),
    median_raw   = median(rho_raw),
    median_rel   = median(rho_rel),
    .groups = "drop"
  )

cat("\n== TEST 4: % of KOs with POSITIVE depth correlation, raw vs relative ==\n")
print(as.data.frame(dir_summary), digits = 3)
cat("\n  If pct_pos_raw is near 100 and pct_pos_rel is near 50, the uniform\n")
cat("  positive pathway direction is a normalisation artefact, and the\n")
cat("  per-KO and pathway tests must be redone on relative abundance.\n")

pT4 <- rho_by_matrix %>%
  pivot_longer(c(rho_raw, rho_rel), names_to = "matrix", values_to = "rho") %>%
  mutate(matrix = recode(matrix,
                         rho_raw = "Raw MAG-weighted RPM (as published)",
                         rho_rel = "Relative (compositional)")) %>%
  ggplot(aes(rho, fill = matrix)) +
  geom_histogram(bins = 60, alpha = 0.7, position = "identity") +
  geom_vline(xintercept = 0, linewidth = 0.4) +
  facet_wrap(~ site, scales = "free_y") +
  labs(x = "Per-KO Spearman rho vs depth", y = "KOs", fill = NULL) +
  theme_diag + theme(legend.position = "bottom")
save_diag(pT4, "pDIAG_C_rho_raw_vs_relative", w = 7, h = 4)

# =============================================================================
# 7. TEST 5 - does the curated redox / C-fix panel survive as a fraction?
#    Only runs if the curated objects from 04_BackMapFunctions.R are present.
# =============================================================================

if (exists("redox_class_rpm")) {

  redox_frac <- redox_class_rpm %>%
    left_join(sample_totals %>% select(sample_dup, ko_total), by = "sample_dup") %>%
    mutate(frac_of_total = sum_KO_rpm / ko_total)

  redox_env <- redox_frac %>%
    group_by(pathway) %>%
    summarise(
      n            = n(),
      p_raw        = kruskal.test(sum_KO_rpm   ~ environment)$p.value,
      p_fraction   = kruskal.test(frac_of_total ~ environment)$p.value,
      med_transient_raw  = median(sum_KO_rpm[environment == transient_lab]),
      med_other_raw      = median(sum_KO_rpm[environment != transient_lab]),
      med_transient_frac = median(frac_of_total[environment == transient_lab]),
      med_other_frac     = median(frac_of_total[environment != transient_lab]),
      .groups = "drop"
    ) %>%
    mutate(
      p_raw_adj      = p.adjust(p_raw,      method = padj_method),
      p_fraction_adj = p.adjust(p_fraction, method = padj_method),
      still_lower_in_transient =
        med_transient_frac < med_other_frac & p_fraction_adj < 0.10
    )

  cat("\n== TEST 5: curated redox / C-fix panel, raw sum vs fraction of total ==\n")
  print(as.data.frame(redox_env), digits = 3)
  cat("\n  'still_lower_in_transient' TRUE means the published claim survives\n")
  cat("  compositional normalisation. FALSE means it was a recruitment effect.\n")

  fwrite(redox_env, file.path(out_tab, "DIAG_curated_panel_raw_vs_fraction_as_used.tsv"),
         sep = "\t")

} else {
  cat("\n== TEST 5 skipped: redox_class_rpm not in memory.\n")
  cat("   Run section 4 of 04_BackMapFunctions.R first if you want this test.\n")
}

# =============================================================================
# 8. Write the records
# =============================================================================

fwrite(sample_totals,
       file.path(out_tab, "DIAG_sample_totals_as_used.tsv"), sep = "\t")
fwrite(tot_depth_site,
       file.path(out_tab, "DIAG_total_vs_depth_by_core_as_used.tsv"), sep = "\t")
fwrite(mag_density,
       file.path(out_tab, "DIAG_mag_density_vs_completeness_as_used.tsv"), sep = "\t")
fwrite(compl_depth_site,
       file.path(out_tab, "DIAG_completeness_vs_depth_by_core_as_used.tsv"), sep = "\t")
fwrite(dir_summary,
       file.path(out_tab, "DIAG_rho_direction_raw_vs_relative_as_used.tsv"), sep = "\t")

cat("\n=== DONE. Read TEST 1 and TEST 4 first. ===\n")
cat("Tables written to:", out_tab, "\n")
cat("Figures written to:", out_fig, "\n")
