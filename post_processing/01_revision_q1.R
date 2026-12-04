# =============================================================================
# 01_revision_q1.R
#
# PURPOSE
#    were the MAG-weighted functional
#   results distorted by MAG completeness, by library size, or by per-sample
#   total MAG recruitment? Answers Reviewer #2 major 3 (how were MAG abundance,
#   completeness and gene abundance accounted for) and major 4 (all 72 pathways
#   positive with depth).
#
# REQUIRES
#    MAG_backmap_abundance_matrix_RPM.rds   40 x 24
#     ko_matrix_density.csv                  23 x 3491
#     KO_curated_redox_class_by_sample.csv  148 x 7
#     KO_withinSite_Stouffer.csv           3478 x 17
#     KO_pathway_Stouffer_sig.csv            72 x 9
#    MAG_meta.rds                              37 x 11
# MAG_backmap_mapping_QC.csv                40 x 6
#     ../ncbi_resubmission/MAG23_manifest_as_used.tsv          23 rows
#
# WHAT IT TESTS
#   TEST 1  per-sample total MAG recruitment vs depth and environment
#           (proxy = MAG RPM; exact = density-weighted rowSums(ko_sample_mat))
#   TEST 2  is KO-per-kb density itself completeness-dependent?
#   TEST 3  is completeness confounded with the gradient?
#   TEST 4  per-KO depth rho computed on RAW vs RELATIVE abundance
#   TEST 5  curated redox / C-fix panel, raw sum vs fraction of sample total
#   TEST 6  dominance: does one MAG carry the MAG-weighted functional signal?
#   TEST 7  arithmetic checks against the submitted manuscript
#
# NOTE ON NORMALISATION
#   ko_sample_mat = mag_rpm %*% ko_density, so its row sums track total MAG
#   recruitment. The dbRDA was run on ko_rel (relative) and is unaffected.
#   The per-KO Stouffer tests, the pathway direction counts and the curated
#   panel were run on the RAW matrix and are the ones at risk.
#
# NOTE ON WHAT THIS DOES NOT DO
#   It measures only. It writes new DIAG_* files and overwrites nothing that
#   belongs to the submitted analysis.
# =============================================================================
suppressPackageStartupMessages({
  library(tidyverse); library(data.table)
})

# =============================================================================
# 0. EDIT HERE - every path, threshold and choice this script makes
# =============================================================================

base_dir    <- "revision_analyses"
helper_dir  <- file.path(base_dir, "helper_not_on_git")
out_tab     <- file.path(base_dir, "ouput_q1_check")
out_fig     <- file.path(base_dir, "ouput_q1_check/figures")
man_path    <- file.path(base_dir, "../ncbi_resubmission/MAG23_manifest_as_used.tsv")

focus_env   <- "Transient"   # interval used by the published per-KO Stouffer tests
min_n_site  <- 5             # fewest samples per core for a within-core rho
cor_method  <- "spearman"    # matches 04_BackMapFunctions.R section 6b
padj_method <- "BH"          # matches the rest of the project
min_prev    <- 3             # KO must be non-zero in >= this many samples (04:148)

## Values printed in the submitted manuscript, checked against here in TEST 7.
## Change these only if the manuscript changes.
ms_n_ko_inventory <- 3490    # SI
ms_n_ko_tested    <- 3478    # MS:5207
ms_n_robust_ko    <- 276     # MS:5208
ms_n_pw_increase  <- 71      # MS:5208 "71 of 72 increasing with depth"
ms_median_recruit <- 9.5     # MS:5120

cat("=============================================================\n")
cat(" 01_revision_q1.R - settings as used\n")
cat("=============================================================\n")
cat("  focus_env  :", focus_env,  "   min_n_site:", min_n_site, "\n")
cat("  cor_method :", cor_method, "   padj      :", padj_method, "\n")
cat("  min_prev   :", min_prev, "\n\n")

if (!dir.exists(out_tab)) dir.create(out_tab, recursive = TRUE)
if (!dir.exists(out_fig)) dir.create(out_fig, recursive = TRUE)

theme_q1 <- theme_bw(base_size = 11) +
  theme(panel.grid.minor = element_blank(),
        strip.background = element_rect(fill = "grey95", colour = NA),
        legend.position  = "bottom")

save_q1 <- function(p, name, w = 6.5, h = 4) {
  ggsave(file.path(out_fig, paste0(name, ".svg")), p, width = w, height = h)
  ggsave(file.path(out_fig, paste0(name, ".png")), p, width = w, height = h, dpi = 300)
  cat("    wrote:", name, ".{svg,png}\n", sep = "")
}

hdr <- function(x) cat("\n=============================================================\n ",
                       x, "\n=============================================================\n")

# =============================================================================
# 1. LOAD AND GUARD
# =============================================================================
hdr("1. LOAD")

rpm   <- readRDS(file.path(helper_dir, "MAG_backmap_abundance_matrix_RPM.rds"))
meta  <- readRDS(file.path(out_tab,    "MAG_meta.rds"))
qc    <- read_csv(file.path(out_tab,   "MAG_backmap_mapping_QC.csv"), show_col_types = FALSE)
dens  <- read.csv(file.path(helper_dir, "ko_matrix_density.csv"), check.names = FALSE)
redox <- read.csv(file.path(helper_dir, "KO_curated_redox_class_by_sample.csv"), check.names = FALSE)
stou  <- read.csv(file.path(helper_dir, "KO_withinSite_Stouffer.csv"), check.names = FALSE)
pw    <- read.csv(file.path(helper_dir, "KO_pathway_Stouffer_sig.csv"), check.names = FALSE)
man   <- fread(man_path, sep = "\t", data.table = FALSE)

mag_cols <- setdiff(names(rpm), "sample")
ko_cols  <- setdiff(names(dens), "bin")

if (nrow(man)  != 23)       stop("Manifest must have 23 rows, has ", nrow(man))
if (length(mag_cols) != 23) stop("RPM matrix must have 23 MAG columns, has ", length(mag_cols))
if (sum(mag_cols %in% man$bin) != 23)
  stop("MAG names do not all match manifest$bin. Do NOT pair by number - fix the key.")
if (sum(dens$bin %in% man$bin) != 23)
  stop("Density matrix bins do not all match manifest$bin.")

cat("  RPM matrix     :", nrow(rpm), "samples x", length(mag_cols), "MAGs\n")
cat("  density matrix :", nrow(dens), "MAGs x", length(ko_cols), "KOs\n")
cat("  meta           :", nrow(meta), "samples\n")
cat("  manifest join  : 23/23 MAGs matched on 'bin'\n")

## long MAG table, with relative (within-sample compositional) abundance
long <- rpm %>%
  pivot_longer(all_of(mag_cols), names_to = "bin", values_to = "rpm") %>%
  inner_join(meta %>% select(sample = sample_dup, site = Site_clean,
                             env = EnvironmentCombined, depth = depth_mid_cm),
             by = "sample") %>%
  group_by(sample) %>% mutate(rel = rpm / sum(rpm)) %>% ungroup() %>%
  left_join(man %>% select(bin, mag_id, gtdb_genus, gtdb_phylum,
                           checkm2_completeness, scg_completeness, checkm2_model),
            by = "bin")

if (n_distinct(long$sample) != 37)
  warning("Joined ", n_distinct(long$sample), " samples, expected 37 - check keys.")

# =============================================================================
# 2. REBUILD ko_sample_mat exactly as 04_BackMapFunctions.R:131,137-149
# =============================================================================
hdr("2. REBUILD ko_sample_mat")

rownames(dens) <- dens$bin
common <- intersect(dens$bin, mag_cols)
M <- as.matrix(rpm[, common]); rownames(M) <- rpm$sample
D <- as.matrix(dens[common, ko_cols])

ks_full <- M %*% D                                   # 04:131
ks <- ks_full[rownames(ks_full) %in% meta$sample_dup, , drop = FALSE]
n0 <- ncol(ks)
ks <- ks[, apply(ks, 2, var) > 0, drop = FALSE]      # 04:137-141 zero variance
n1 <- ncol(ks)
ks <- ks[, colSums(ks > 0) >= min_prev, drop = FALSE] # 04:146-149 prevalence
n2 <- ncol(ks)

cat(sprintf("  KOs: %d -> %d (zero-variance) -> %d (prevalence >= %d)\n",
            n0, n1, n2, min_prev))
cat(sprintf("  rebuilt ko_sample_mat: %d samples x %d KOs\n", nrow(ks), ncol(ks)))

ko_rel <- sweep(ks, 1, rowSums(ks), "/")             # 099:689

totals <- tibble(
  sample_dup = rownames(ks),
  ko_total   = rowSums(ks)
) %>%
  left_join(
    rpm %>% mutate(mag_rpm_total = rowSums(across(all_of(mag_cols)))) %>%
      select(sample_dup = sample, mag_rpm_total), by = "sample_dup") %>%
  left_join(qc %>% select(sample_dup = sample, pct_MAGs_of_total, total_reads),
            by = "sample_dup") %>%
  left_join(meta %>% select(sample_dup, site = Site_clean,
                            env = EnvironmentCombined, depth = depth_mid_cm),
            by = "sample_dup") %>%
  mutate(env = factor(env, levels = c("Marine", "Transient", "Freshwater")))

# =============================================================================
# 3. TEST 1 - does per-sample total track depth and environment?
# =============================================================================
hdr("TEST 1: total MAG-weighted abundance vs the gradient")

cat(sprintf("  ko_total          %.4g - %.4g  (%.1f-fold)\n",
            min(totals$ko_total), max(totals$ko_total),
            max(totals$ko_total) / min(totals$ko_total)))
cat(sprintf("  pct_MAGs_of_total %.2f - %.2f%% (median %.2f%%)\n\n",
            min(totals$pct_MAGs_of_total), max(totals$pct_MAGs_of_total),
            median(totals$pct_MAGs_of_total)))

rho_tab <- function(df, label) {
  df %>% group_by(site) %>% filter(n() >= min_n_site) %>%
    summarise(
      n        = n(),
      rho_exact = cor(ko_total,      depth, method = cor_method),
      p_exact   = cor.test(ko_total, depth, method = cor_method, exact = FALSE)$p.value,
      rho_proxy = cor(pct_MAGs_of_total,      depth, method = cor_method),
      p_proxy   = cor.test(pct_MAGs_of_total, depth, method = cor_method, exact = FALSE)$p.value,
      .groups = "drop") %>%
    mutate(subset = label, .before = 1)
}

t1 <- bind_rows(
  rho_tab(totals,                            "all 37"),
  rho_tab(totals %>% filter(env == focus_env), focus_env)
)
cat("-- within-core Spearman vs depth --\n")
print(as.data.frame(t1), digits = 3)

## Stouffer combination across cores, within the focus interval
tf <- t1 %>% filter(subset == focus_env)
z  <- qnorm(1 - tf$p_exact / 2) * sign(tf$rho_exact)
Z  <- sum(z) / sqrt(length(z))
cat(sprintf("\n  Stouffer Z across cores (%s, exact) = %+.3f, two-sided p = %.4f\n",
            focus_env, Z, 2 * pnorm(-abs(Z))))

cat("\n-- core-adjusted linear model, all 37 --\n")
print(summary(lm(log10(ko_total) ~ depth + site, data = totals))$coefficients, digits = 3)

cat("\n-- by environment --\n")
print(as.data.frame(totals %>% group_by(env) %>%
  summarise(n = n(), median_pct = median(pct_MAGs_of_total),
            median_ko_total = median(ko_total), .groups = "drop")), digits = 4)
print(kruskal.test(ko_total ~ env, data = totals))

pA <- ggplot(totals, aes(depth, ko_total, colour = env)) +
  geom_point(size = 2) +
  geom_smooth(aes(group = 1), method = "lm", se = FALSE,
              colour = "grey40", linewidth = 0.5, formula = y ~ x) +
  facet_wrap(~ site, scales = "free_x") + scale_y_log10() +
  labs(x = "Depth (cm)", y = "Total MAG-weighted KO abundance (log10)",
       colour = NULL, title = "TEST 1: if this slopes, raw-matrix results inherit it") +
  theme_q1
save_q1(pA, "pQ1_A_total_vs_depth")

# =============================================================================
# 4. TEST 2 - is KO-per-kb density completeness-dependent?
# =============================================================================
hdr("TEST 2: KO-per-kb vs completeness")

mag_dens <- dens %>%
  mutate(ko_per_kb = rowSums(across(all_of(ko_cols)))) %>%
  select(bin, ko_per_kb) %>%
  left_join(man %>% select(bin, mag_id, checkm2_completeness,
                           scg_completeness, checkm2_model), by = "bin")

ct_c <- cor.test(mag_dens$ko_per_kb, mag_dens$checkm2_completeness,
                 method = cor_method, exact = FALSE)
ct_s <- cor.test(mag_dens$ko_per_kb, mag_dens$scg_completeness,
                 method = cor_method, exact = FALSE)
cat(sprintf("  vs CheckM2 completeness : rho = %+.3f, p = %.3g\n", ct_c$estimate, ct_c$p.value))
cat(sprintf("  vs DAS Tool SCG         : rho = %+.3f, p = %.3g\n", ct_s$estimate, ct_s$p.value))
cat("  rho near 0 => per-kb density is completeness-robust, and no explicit\n")
cat("  completeness correction is warranted (answer to R2 major 3).\n")

pB <- ggplot(mag_dens, aes(checkm2_completeness, ko_per_kb)) +
  geom_point(aes(colour = checkm2_model), size = 2.5) +
  geom_smooth(method = "lm", se = FALSE, colour = "grey40",
              linewidth = 0.5, formula = y ~ x) +
  labs(x = "CheckM2 completeness (%)", y = "Total KO per kb", colour = NULL,
       title = sprintf("TEST 2: rho = %+.3f, p = %.3g", ct_c$estimate, ct_c$p.value)) +
  theme_q1
save_q1(pB, "pQ1_B_density_vs_completeness", w = 6, h = 4.5)

# =============================================================================
# 5. TEST 3 - is completeness confounded with the gradient?
# =============================================================================
hdr("TEST 3: abundance-weighted completeness vs the gradient")

compl <- man$checkm2_completeness[match(common, man$bin)]
if (any(is.na(compl))) stop("Completeness missing for some MAGs.")
wmean <- as.vector(M[rownames(ks), ] %*% compl) / rowSums(M[rownames(ks), ])

totals <- totals %>% mutate(wmean_completeness = wmean[match(sample_dup, rownames(ks))])

t3 <- totals %>% group_by(site) %>% filter(n() >= min_n_site) %>%
  summarise(n = n(),
            rho = cor(wmean_completeness, depth, method = cor_method),
            p   = cor.test(wmean_completeness, depth, method = cor_method,
                           exact = FALSE)$p.value, .groups = "drop") %>%
  mutate(p_adj = p.adjust(p, method = padj_method))
print(as.data.frame(t3), digits = 3)
cat("\n  by environment:\n")
print(as.data.frame(totals %>% group_by(env) %>%
  summarise(n = n(), median_wmean_compl = median(wmean_completeness),
            .groups = "drop")), digits = 4)

# =============================================================================
# 6. TEST 4 - per-KO depth rho, RAW vs RELATIVE
# =============================================================================
hdr("TEST 4: per-KO depth direction, raw vs compositional")

foc_samples <- totals$sample_dup[totals$env == focus_env]
rho_mat <- map_dfr(unique(totals$site), function(s) {
  smp <- intersect(foc_samples, totals$sample_dup[totals$site == s])
  if (length(smp) < min_n_site) return(NULL)
  d    <- totals$depth[match(smp, totals$sample_dup)]
  keep <- apply(ks[smp, , drop = FALSE], 2, function(x) sd(x) > 0)
  tibble(site = s, KO = colnames(ks)[keep],
         rho_raw = apply(ks[smp, keep, drop = FALSE],     2, function(x) cor(x, d, method = cor_method)),
         rho_rel = apply(ko_rel[smp, keep, drop = FALSE], 2, function(x) cor(x, d, method = cor_method)))
})

t4 <- rho_mat %>% group_by(site) %>%
  summarise(n_KO = n(),
            pct_pos_raw = 100 * mean(rho_raw > 0),
            pct_pos_rel = 100 * mean(rho_rel > 0),
            median_raw  = median(rho_raw),
            median_rel  = median(rho_rel), .groups = "drop")
print(as.data.frame(t4), digits = 3)
cat("\n  If raw is near 100% and relative near 50%, the uniform pathway direction\n")
cat("  is a library-size artefact. If BOTH are skewed, it is not - see TEST 6.\n")

pC <- rho_mat %>%
  pivot_longer(c(rho_raw, rho_rel), names_to = "matrix", values_to = "rho") %>%
  mutate(matrix = recode(matrix, rho_raw = "Raw (as published)",
                                 rho_rel = "Relative (compositional)")) %>%
  ggplot(aes(rho, fill = matrix)) +
  geom_histogram(bins = 60, alpha = 0.65, position = "identity") +
  geom_vline(xintercept = 0, linewidth = 0.4) +
  facet_wrap(~ site, scales = "free_y") +
  labs(x = "Per-KO Spearman rho vs depth", y = "KOs", fill = NULL,
       title = "TEST 4: direction of per-KO depth trends") +
  theme_q1
save_q1(pC, "pQ1_C_rho_raw_vs_relative", w = 7.5, h = 4)

# =============================================================================
# 7. TEST 5 - curated redox / C-fix panel, raw sum vs fraction of total
#    This is the manuscript's headline functional claim.
# =============================================================================
hdr("TEST 5: curated redox / C-fix panel")

rf <- redox %>%
  left_join(totals %>% select(sample_dup, ko_total), by = "sample_dup") %>%
  mutate(frac = sum_KO_rpm / ko_total,
         environment = factor(environment, levels = c("Marine", "Transient", "Freshwater")))
if (any(is.na(rf$ko_total))) stop("Curated panel samples not all matched to ko_total.")

t5 <- rf %>% group_by(pathway) %>%
  summarise(n = n(),
            p_raw  = kruskal.test(sum_KO_rpm ~ environment)$p.value,
            p_frac = kruskal.test(frac       ~ environment)$p.value,
            med_T_raw  = median(sum_KO_rpm[environment == focus_env]),
            med_O_raw  = median(sum_KO_rpm[environment != focus_env]),
            med_T_frac = median(frac[environment == focus_env]),
            med_O_frac = median(frac[environment != focus_env]),
            .groups = "drop") %>%
  mutate(p_raw_adj  = p.adjust(p_raw,  method = padj_method),
         p_frac_adj = p.adjust(p_frac, method = padj_method),
         lower_in_T_raw  = med_T_raw  < med_O_raw,
         lower_in_T_frac = med_T_frac < med_O_frac,
         claim_survives  = lower_in_T_raw & lower_in_T_frac)
print(as.data.frame(t5 %>% select(pathway, n, p_raw_adj, p_frac_adj,
                                  lower_in_T_raw, lower_in_T_frac, claim_survives)),
      digits = 3)
cat(sprintf("\n  claim survives compositional normalisation for %d of %d pathways\n",
            sum(t5$claim_survives), nrow(t5)))

pD <- rf %>%
  ggplot(aes(environment, frac, fill = environment)) +
  geom_boxplot(outlier.size = 0.8, alpha = 0.8) +
  facet_wrap(~ pathway, scales = "free_y") +
  labs(x = NULL, y = "Curated panel KO abundance / sample total", fill = NULL,
       title = "TEST 5: curated panel as a fraction of sample total") +
  theme_q1
save_q1(pD, "pQ1_D_curated_panel_fraction", w = 7, h = 5)

# =============================================================================
# 8. TEST 6 - dominance: does one MAG carry the functional signal?
# =============================================================================
hdr("TEST 6: MAG dominance")

foc <- long %>% filter(env == focus_env)
dom <- foc %>% group_by(mag_id, gtdb_genus, gtdb_phylum) %>%
  summarise(mean_rpm = mean(rpm), .groups = "drop") %>%
  arrange(desc(mean_rpm)) %>%
  mutate(share_pct = 100 * mean_rpm / sum(mean_rpm),
         cum_share = cumsum(share_pct))
cat("-- top 6 MAGs by abundance within", focus_env, "--\n")
print(as.data.frame(head(dom, 6)), digits = 3)
cat(sprintf("\n  top MAG = %s (%s) at %.1f%% of all MAG abundance\n",
            dom$mag_id[1], dom$gtdb_genus[1], dom$share_pct[1]))

per <- foc %>% group_by(site, mag_id) %>%
  filter(n() >= min_n_site, sd(rpm) > 0) %>%
  summarise(rho_raw = cor(rpm, depth, method = cor_method),
            rho_rel = cor(rel, depth, method = cor_method),
            mean_rpm = mean(rpm), .groups = "drop")
pm <- per %>% group_by(mag_id) %>%
  summarise(mean_rho_raw = mean(rho_raw), mean_rho_rel = mean(rho_rel),
            mean_rpm = mean(mean_rpm), .groups = "drop")
w <- pm$mean_rpm / sum(pm$mean_rpm)
cat(sprintf("\n  MAGs trending positive, unweighted : %d / %d (%.0f%%)\n",
            sum(pm$mean_rho_raw > 0), nrow(pm), 100 * mean(pm$mean_rho_raw > 0)))
cat(sprintf("  ABUNDANCE-WEIGHTED positive share  : %.0f%%\n", 100 * sum(w * (pm$mean_rho_raw > 0))))
cat(sprintf("  abundance-weighted mean rho        : %+.3f raw | %+.3f relative\n",
            sum(w * pm$mean_rho_raw), sum(w * pm$mean_rho_rel)))

## Does the dominant MAG's gene content explain the published KO directions?
top_bin <- man$bin[man$mag_id == dom$mag_id[1]]
d_top   <- as.numeric(dens[top_bin, ko_cols])
in_top  <- ko_cols[d_top > 0]
stou <- stou %>% mutate(in_top_mag = KO %in% in_top,
                        robust_lgl = as.logical(robust))
cat(sprintf("\n  %s encodes %d of %d KOs (%.0f%%)\n",
            dom$mag_id[1], length(in_top), length(ko_cols),
            100 * length(in_top) / length(ko_cols)))
t6 <- stou %>% group_by(in_top_mag) %>%
  summarise(n_KO = n(), median_mean_rho = median(mean_rho, na.rm = TRUE),
            pct_positive = 100 * mean(mean_rho > 0, na.rm = TRUE),
            n_robust = sum(robust_lgl, na.rm = TRUE), .groups = "drop")
print(as.data.frame(t6), digits = 3)
wt <- wilcox.test(mean_rho ~ in_top_mag, data = stou)
cat(sprintf("  Wilcoxon mean_rho ~ in_top_mag: W = %.0f, p = %.3g\n", wt$statistic, wt$p.value))

## Sharing structure: do widely shared KOs behave differently from MAG-specific ones?
t6b <- stou %>% group_by(n_mags) %>%
  summarise(n_KO = n(), median_rho = median(mean_rho, na.rm = TRUE),
            pct_pos = 100 * mean(mean_rho > 0, na.rm = TRUE), .groups = "drop") %>%
  arrange(n_mags)
cat("\n-- published mean_rho by how many MAGs carry the KO --\n")
print(as.data.frame(t6b), digits = 3)

pE <- ggplot(t6b, aes(n_mags, pct_pos)) +
  geom_hline(yintercept = 50, linetype = 2, colour = "grey50") +
  geom_point(aes(size = n_KO)) + geom_smooth(se = FALSE, method = "loess",
                                             formula = y ~ x, colour = "grey30", linewidth = 0.5) +
  labs(x = "Number of MAGs carrying the KO", y = "% of KOs increasing with depth",
       size = "KOs", title = "TEST 6: direction depends on MAG sharing, not function") +
  theme_q1
save_q1(pE, "pQ1_E_direction_by_mag_sharing", w = 6.5, h = 4)

# =============================================================================
# 9. TEST 7 - arithmetic checks against the submitted manuscript
# =============================================================================
hdr("TEST 7: numbers against the manuscript")

pw_inc <- sum(pw$direction == "Increases with depth")
chk <- tibble(
  item = c("KO inventory", "KOs tested", "robust KOs",
           "pathways increasing", "median recruitment (37 libs)",
           "median recruitment (40 QC rows)"),
  manuscript = c(ms_n_ko_inventory, ms_n_ko_tested, ms_n_robust_ko,
                 ms_n_pw_increase, ms_median_recruit, ms_median_recruit),
  recomputed = c(length(ko_cols), nrow(stou), sum(stou$robust_lgl, na.rm = TRUE),
                 pw_inc, round(median(totals$pct_MAGs_of_total), 2),
                 round(median(qc$pct_MAGs_of_total), 2))
) %>% mutate(agrees = abs(manuscript - recomputed) < 0.051)
print(as.data.frame(chk))
cat("\n  'KOs tested' comes from KO_withinSite_Stouffer.csv, i.e. the Stouffer\n")
cat("  stage - NOT the zero-variance/prevalence filters, which drop nothing here.\n")
cat("  That is the answer to Reviewer #1 comment 4.\n")

# =============================================================================
# 10. RECORDS
# =============================================================================
hdr("10. WRITE")

write_tsv(totals,   file.path(out_tab, "DIAG_sample_totals_as_used.tsv"))
write_tsv(t1,       file.path(out_tab, "DIAG_test1_rho_by_core_as_used.tsv"))
write_tsv(mag_dens, file.path(out_tab, "DIAG_test2_density_vs_completeness_as_used.tsv"))
write_tsv(t3,       file.path(out_tab, "DIAG_test3_completeness_vs_depth_as_used.tsv"))
write_tsv(t4,       file.path(out_tab, "DIAG_test4_rho_direction_as_used.tsv"))
write_tsv(t5,       file.path(out_tab, "DIAG_test5_curated_panel_as_used.tsv"))
write_tsv(dom,      file.path(out_tab, "DIAG_test6_mag_share_as_used.tsv"))
write_tsv(pm,       file.path(out_tab, "DIAG_test6_per_mag_rho_as_used.tsv"))
write_tsv(t6b,      file.path(out_tab, "DIAG_test6_rho_by_mag_sharing_as_used.tsv"))
write_tsv(chk,      file.path(out_tab, "DIAG_test7_manuscript_checks_as_used.tsv"))

cat("  10 tables ->", out_tab, "\n")
cat("   5 figures ->", out_fig, "\n")
cat("\n=== 01_revision_q1.R complete ===\n")

# =============================================================================
# 11. SUPPLEMENTARY FIGURE S[NEW] - three panels for the revision
#     A  KO density per kb vs CheckM2 completeness   (R2 major 3)
#     B  depth-trend direction vs MAG sharing        (R2 major 4, mechanism)
#     C  curated redox/C-fix panel as a fraction     (headline robustness)
#     Appended to 01_revision_q1.R - uses mag_dens, t6b and rf from above.
# =============================================================================
hdr("11. SUPPLEMENTARY FIGURE")

suppressPackageStartupMessages({ library(patchwork); library(scales) })

## Panel C source table was not written before - write it now
write_tsv(rf %>% select(sample_dup, environment, site, depth_cm, pathway,
                        sum_KO_rpm, ko_total, frac),
          file.path(out_tab, "DIAG_test5_curated_panel_by_sample_as_used.tsv"))

theme_sup <- theme_bw(base_size = 9) +
  theme(panel.grid.minor = element_blank(),
        strip.background  = element_rect(fill = "grey95", colour = NA),
        strip.text        = element_text(size = 8),
        legend.key.size   = unit(0.4, "cm"),
        legend.position   = "bottom",
        plot.tag          = element_text(face = "bold", size = 11))

## -- Panel A -----------------------------------------------------------------
ctA <- cor.test(mag_dens$ko_per_kb, mag_dens$checkm2_completeness,
                method = cor_method, exact = FALSE)
pA_sup <- ggplot(mag_dens, aes(checkm2_completeness, ko_per_kb)) +
  geom_smooth(method = "lm", se = TRUE, colour = "grey45",
              fill = "grey85", linewidth = 0.4, formula = y ~ x) +
  geom_point(aes(shape = checkm2_model), size = 2, stroke = 0.5,
             fill = "grey30", colour = "grey20") +
  scale_shape_manual(values = c(21, 24)) +
  annotate("text", x = -Inf, y = Inf, hjust = -0.08, vjust = 1.6, size = 2.9,
           label = sprintf("rho = %+.2f, P = %.2f", ctA$estimate, ctA$p.value)) +
  labs(x = "CheckM2 completeness (%)", y = "Total KO density (KO per kb)",
       shape = NULL) +
  theme_sup

## -- Panel B -----------------------------------------------------------------
ctB <- cor.test(t6b$n_mags, t6b$pct_pos, method = cor_method, exact = FALSE)
pB_sup <- ggplot(t6b, aes(n_mags, pct_pos)) +
  geom_hline(yintercept = 50, linetype = 2, colour = "grey55", linewidth = 0.4) +
  geom_smooth(method = "lm", se = TRUE, colour = "grey45",
              fill = "grey85", linewidth = 0.4, formula = y ~ x) +
  geom_point(aes(size = n_KO), shape = 21, fill = "grey30", colour = "grey20") +
  scale_size_continuous(range = c(1, 5), breaks = c(100, 500, 950)) +
  annotate("text", x = Inf, y = Inf, hjust = 1.05, vjust = 1.6, size = 2.9,
           label = sprintf("rho = %+.2f, P = %.3f", ctB$estimate, ctB$p.value)) +
  labs(x = "Number of MAGs carrying the KO",
       y = "KOs increasing with depth (%)", size = "KOs") +
  theme_sup

## -- Panel C -----------------------------------------------------------------
## Three groups shown separately on purpose: the published test is
## Transient vs Stable (Marine + Freshwater pooled, Tables S18F-G), but the
## three-group medians are what a reader needs to judge "intermediate vs
## distinct". Facet strips carry the pooled BH q from TEST 5.
pC_strip <- setNames(
  sprintf("%s\n(pooled q = %.3f)", t5$pathway, t5$p_frac_adj), t5$pathway)

pC_sup <- rf %>%
  ggplot(aes(environment, frac, fill = environment)) +
  geom_boxplot(outlier.size = 0.6, linewidth = 0.3, alpha = 0.85,
               show.legend = FALSE) +
  facet_wrap(~ pathway, scales = "free_y", nrow = 1,
             labeller = labeller(pathway = pC_strip)) +
  scale_y_continuous(labels = label_scientific(digits = 1),
                     expand = expansion(mult = c(0.05, 0.12))) +
  scale_fill_grey(start = 0.4, end = 0.92) +
  labs(x = NULL, y = "Curated KO abundance /\nsample total") +
  theme_sup +
  theme(axis.text.x = element_text(angle = 30, hjust = 1),
        strip.text  = element_text(size = 7.2, lineheight = 1.1))

## Pairwise Wilcoxon between all three environments, for the record
pair_tab <- map_dfr(unique(rf$pathway), function(p) {
  d  <- rf %>% filter(pathway == p)
  pw <- pairwise.wilcox.test(d$frac, d$environment,
                             p.adjust.method = padj_method, exact = FALSE)
  as.data.frame(as.table(pw$p.value)) %>%
    filter(!is.na(Freq)) %>%
    transmute(pathway = p, group1 = Var1, group2 = Var2, p_adj = Freq)
})
med_tab <- rf %>% group_by(pathway) %>%
  summarise(med_Marine = median(frac[environment == "Marine"]),
            med_Transient = median(frac[environment == "Transient"]),
            med_Freshwater = median(frac[environment == "Freshwater"]),
            transient_lowest = med_Transient < med_Marine &
                               med_Transient < med_Freshwater,
            .groups = "drop")
cat("\n-- curated panel, three-group medians --\n")
print(as.data.frame(med_tab), digits = 3)
cat("\n-- pairwise Wilcoxon (BH) --\n")
print(as.data.frame(pair_tab), digits = 3)
write_tsv(med_tab,  file.path(out_tab, "DIAG_test5_three_group_medians_as_used.tsv"))
write_tsv(pair_tab, file.path(out_tab, "DIAG_test5_pairwise_as_used.tsv"))

figS_new <- (pA_sup | pB_sup) / pC_sup +
  plot_layout(heights = c(1, 1.05)) +
  plot_annotation(tag_levels = "A")

ggsave(file.path(out_fig, "FigS_NEW_revision_panels.svg"), figS_new,
       width = 7.2, height = 6.4)
ggsave(file.path(out_fig, "FigS_NEW_revision_panels.png"), figS_new,
       width = 7.2, height = 6.4, dpi = 400)
cat("    wrote: FigS_NEW_revision_panels.{svg,png}\n")
cat("    wrote: DIAG_test5_curated_panel_by_sample_as_used.tsv\n")

# =============================================================================
# 12. SOURCE TABLES FOR EVERY FIGURE
# =============================================================================
hdr("12. FIGURE SOURCE TABLES")

## pQ1_C was drawn from rho_mat, which was not written out before
write_tsv(rho_mat, file.path(out_tab, "DIAG_test4_per_KO_rho_as_used.tsv"))

fig_index <- tibble::tribble(
  ~figure,                          ~source_table,                                     ~panel_of,
  "pQ1_A_total_vs_depth",           "DIAG_sample_totals_as_used.tsv",                  "response letter only",
  "pQ1_B_density_vs_completeness",  "DIAG_test2_density_vs_completeness_as_used.tsv",  "FigS_NEW panel A",
  "pQ1_C_rho_raw_vs_relative",      "DIAG_test4_per_KO_rho_as_used.tsv",               "response letter only",
  "pQ1_D_curated_panel_fraction",   "DIAG_test5_curated_panel_by_sample_as_used.tsv",  "FigS_NEW panel C",
  "pQ1_E_direction_by_mag_sharing", "DIAG_test6_rho_by_mag_sharing_as_used.tsv",       "FigS_NEW panel B",
  "FigS_NEW_revision_panels",       "the three tables above, panels A/B/C",            "manuscript supplement"
)
write_tsv(fig_index, file.path(out_tab, "FIGURE_SOURCE_TABLES.tsv"))
print(as.data.frame(fig_index))
cat("\n  wrote: DIAG_test4_per_KO_rho_as_used.tsv, FIGURE_SOURCE_TABLES.tsv\n")
cat("\n=== 01_revision_q1.R (with figure section) complete ===\n")


# =============================================================================
# 13. POLISHED SUPPLEMENTARY FIGURE — paste below Section 12
# =============================================================================

cols_env <- c(
  Marine     = "#CD5C5C",
  Transient  = "#71797E",
  Freshwater = "#4682B4"
)
env_order <- c("Marine", "Transient", "Freshwater")

sup_font      <- "sans"
sup_width_in  <- 7.2
sup_height_in <- 6.4
sup_dpi       <- 400
sup_stem      <- "FigS_NEW_revision_panels_12pt"

# Text geoms use mm by default; theme text sizes are in pt.
annotation_size <- 12 / ggplot2::.pt

theme_sup_12 <- ggplot2::theme_bw(base_size = 12, base_family = sup_font) +
  ggplot2::theme(
    axis.text        = ggplot2::element_text(size = 12, colour = "black"),
    axis.title       = ggplot2::element_text(size = 12),
    legend.text      = ggplot2::element_text(size = 12),
    legend.title     = ggplot2::element_text(size = 12),
    strip.text       = ggplot2::element_text(size = 12, lineheight = 1.05),
    plot.tag         = ggplot2::element_text(size = 12, face = "bold"),
    panel.grid.minor = ggplot2::element_blank(),
    panel.grid.major.x = ggplot2::element_blank(),
    panel.grid.major.y = ggplot2::element_line(
      colour = "grey90", linewidth = 0.25
    ),
    panel.border = ggplot2::element_rect(
      colour = "grey70", fill = NA, linewidth = 0.3
    ),
    strip.background = ggplot2::element_rect(fill = "grey95", colour = NA),
    panel.spacing    = grid::unit(0.8, "lines"),
    legend.key.size  = grid::unit(0.4, "cm"),
    legend.position  = "bottom"
  )

# A — KO density versus completeness
pA_sup_12 <- ggplot2::ggplot(
  mag_dens, ggplot2::aes(checkm2_completeness, ko_per_kb)
) +
  ggplot2::geom_smooth(
    method = "lm", formula = y ~ x, se = TRUE,
    colour = "grey45", fill = "grey85", linewidth = 0.4
  ) +
  ggplot2::geom_point(
    ggplot2::aes(shape = checkm2_model),
    size = 1.6, stroke = 0.4, fill = "grey30", colour = "grey20"
  ) +
  ggplot2::scale_shape_manual(values = c(21, 24)) +
  ggplot2::annotate(
    "text", x = -Inf, y = Inf, hjust = -0.05, vjust = 1.4,
    size = annotation_size, family = sup_font,
    label = sprintf("rho = %+.2f, P = %.2f", ctA$estimate, ctA$p.value)
  ) +
  ggplot2::scale_y_continuous(
    expand = ggplot2::expansion(mult = c(0.05, 0.16))
  ) +
  ggplot2::labs(
    x = "CheckM2 completeness (%)",
    y = "Total KO density (KO per kb)",
    shape = NULL
  ) +
  theme_sup_12

# B — Depth-trend direction versus MAG sharing
pB_sup_12 <- ggplot2::ggplot(
  t6b, ggplot2::aes(n_mags, pct_pos)
) +
  ggplot2::geom_hline(
    yintercept = 50, linetype = 2, colour = "grey55", linewidth = 0.4
  ) +
  ggplot2::geom_smooth(
    method = "lm", formula = y ~ x, se = TRUE,
    colour = "grey45", fill = "grey85", linewidth = 0.4
  ) +
  ggplot2::geom_point(
    ggplot2::aes(size = n_KO), shape = 21, stroke = 0.4,
    fill = "grey30", colour = "grey20"
  ) +
  ggplot2::scale_size_continuous(
    range = c(0.9, 4.2), breaks = c(100, 500, 950)
  ) +
  ggplot2::annotate(
    "text", x = Inf, y = Inf, hjust = 1.05, vjust = 1.4,
    size = annotation_size, family = sup_font,
    label = sprintf("rho = %+.2f, P = %.3f", ctB$estimate, ctB$p.value)
  ) +
  ggplot2::scale_y_continuous(
    expand = ggplot2::expansion(mult = c(0.05, 0.16))
  ) +
  ggplot2::labs(
    x = "Number of MAGs carrying the KO",
    y = "KOs increasing with depth (%)",
    size = "KOs"
  ) +
  theme_sup_12

# C — Curated KO fraction by environment
# Stop rather than silently hide an unexpected environment on the x-axis.
env_observed <- unique(as.character(rf$environment[!is.na(rf$environment)]))
env_unmapped <- setdiff(env_observed, env_order)
if (length(env_unmapped)) {
  stop("Unmapped Panel C environment(s): ", paste(env_unmapped, collapse = ", "))
}

pC_sup_12 <- ggplot2::ggplot(
  rf, ggplot2::aes(environment, frac, fill = environment)
) +
  ggplot2::geom_boxplot(
    outlier.size = 0.6, linewidth = 0.3,
    colour = "grey25", show.legend = FALSE
  ) +
  ggplot2::facet_wrap(
    ~ pathway, scales = "free_y", nrow = 1,
    labeller = ggplot2::labeller(pathway = pC_strip)
  ) +
  ggplot2::scale_x_discrete(limits = env_order) +
  ggplot2::scale_fill_manual(values = cols_env) +
  ggplot2::scale_y_continuous(
    labels = scales::label_scientific(digits = 1),
    expand = ggplot2::expansion(mult = c(0.05, 0.12))
  ) +
  ggplot2::labs(x = NULL, y = "Curated KO abundance /\nsample total") +
  theme_sup_12 +
  ggplot2::theme(
    axis.text.x = ggplot2::element_text(
      size = 12, angle = 45, hjust = 1, vjust = 1
    )
  )

figS_new_12 <- (pA_sup_12 | pB_sup_12) / pC_sup_12 +
  patchwork::plot_layout(heights = c(1, 1.15)) +
  patchwork::plot_annotation(tag_levels = "A")

dir.create(out_fig, recursive = TRUE, showWarnings = FALSE)

ggplot2::ggsave(
  filename = file.path(out_fig, paste0(sup_stem, ".svg")),
  plot = figS_new_12, device = "svg",
  width = 8.5 , height = 7, units = "in"
)

ggplot2::ggsave(
  filename = file.path(out_fig, paste0(sup_stem, ".png")),
  plot = figS_new_12, device = "png",
  width = 8, height = sup_height_in, units = "in",
  dpi = sup_dpi, bg = "white"
)

print(figS_new_12)


# =============================================================================
# 13. POLISHED SUPPLEMENTARY FIGURE (styling only; replaces previous Section 13)
#     Uses objects from above: mag_dens, t6b, rf, pC_strip, ctA, ctB
#     Requires: ggplot2, patchwork, scales
# =============================================================================

## ---- 13.0 Settings ----------------------------------------------------------
cols_env  <- c(Marine = "#CD5C5C", Transient = "#71797E", Freshwater = "#4682B4")
env_order <- c("Marine", "Transient", "Freshwater")

sup_font      <- "sans"   # [NEEDS CONFIRMATION: font on Mac AND Slurm/Linux]
sup_width_in  <- 8
sup_height_in <- 7
sup_dpi       <- 400
sup_stem      <- "FigS_NEW_revision_panels_12pt"

panel_A_use_cross <- TRUE    # TRUE: point (16) vs cross (4) for checkm2_model; FALSE: old 21/24
panel_B_size_by_nko <- FALSE # FALSE: small uniform points; TRUE: size = n_KO (small range)
pt_size   <- 1.4             # small points, panels A and B
annotation_size <- 12 / ggplot2::.pt    # theme text is pt; geom_text is mm

## ---- 13.1 Theme -------------------------------------------------------------
theme_sup_12 <- ggplot2::theme_classic(base_size = 12, base_family = sup_font) +
  ggplot2::theme(
    axis.text          = ggplot2::element_text(size = 12, colour = "black"),
    axis.title         = ggplot2::element_text(size = 12),
    legend.text        = ggplot2::element_text(size = 12),
    legend.title       = ggplot2::element_text(size = 12),
    strip.text         = ggplot2::element_text(size = 12, lineheight = 1.05),
    strip.background   = ggplot2::element_blank(),
    plot.tag           = ggplot2::element_text(size = 12, face = "bold"),
    panel.grid.major.y = ggplot2::element_line(colour = "grey92", linewidth = 0.25),
    panel.grid.major.x = ggplot2::element_blank(),
    panel.grid.minor   = ggplot2::element_blank(),
    axis.line          = ggplot2::element_line(colour = "grey35", linewidth = 0.4),
    panel.spacing      = grid::unit(0.8, "lines"),
    legend.key.size    = grid::unit(0.4, "cm"),
    legend.position    = "bottom"
  )

## ---- 13.2 Panel A: KO density vs completeness -------------------------------
shapes_A <- if (panel_A_use_cross) c(16, 4) else c(21, 24)

pA_sup_12 <- ggplot2::ggplot(mag_dens, ggplot2::aes(checkm2_completeness, ko_per_kb)) +
  ggplot2::geom_smooth(method = "lm", formula = y ~ x, se = TRUE,
                       colour = "grey45", fill = "grey88", linewidth = 0.4) +
  ggplot2::geom_point(ggplot2::aes(shape = checkm2_model),
                      size = pt_size, stroke = 0.6, colour = "grey20", fill = "grey30") +
  ggplot2::scale_shape_manual(values = shapes_A) +
  ggplot2::annotate("text", x = -Inf, y = Inf, hjust = -0.05, vjust = 1.4,
                    size = annotation_size, family = sup_font,
                    label = sprintf("rho = %+.2f, P = %.2f", ctA$estimate, ctA$p.value)) +
  ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0.05, 0.16))) +
  ggplot2::labs(x = "CheckM2 completeness (%)", y = "Total KO density (KO per kb)",
                shape = NULL) +
  theme_sup_12

## ---- 13.3 Panel B: direction vs MAG sharing ---------------------------------
pB_sup_12 <- ggplot2::ggplot(t6b, ggplot2::aes(n_mags, pct_pos)) +
  ggplot2::geom_hline(yintercept = 50, linetype = 2, colour = "grey55", linewidth = 0.4) +
  ggplot2::geom_smooth(method = "lm", formula = y ~ x, se = TRUE,
                       colour = "grey45", fill = "grey88", linewidth = 0.4)

pB_sup_12 <- if (panel_B_size_by_nko) {
  pB_sup_12 +
    ggplot2::geom_point(ggplot2::aes(size = n_KO), shape = 21, stroke = 0.4,
                        fill = "grey30", colour = "grey20") +
    ggplot2::scale_size_continuous(range = c(0.8, 2.6), breaks = c(100, 500, 950))
} else {
  pB_sup_12 +
    ggplot2::geom_point(size = pt_size, shape = 16, colour = "grey20")
}

pB_sup_12 <- pB_sup_12 +
  ggplot2::annotate("text", x = Inf, y = Inf, hjust = 1.05, vjust = 1.4,
                    size = annotation_size, family = sup_font,
                    label = sprintf("rho = %+.2f, P = %.3f", ctB$estimate, ctB$p.value)) +
  ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0.05, 0.16))) +
  ggplot2::labs(x = "Number of MAGs carrying the KO",
                y = "KOs increasing with depth (%)", size = "KOs") +
  theme_sup_12

## ---- 13.4 Panel C: curated KO fraction by environment -----------------------
env_unmapped <- setdiff(unique(as.character(rf$environment[!is.na(rf$environment)])), env_order)
if (length(env_unmapped))
  stop("Unmapped Panel C environment(s): ", paste(env_unmapped, collapse = ", "))

pC_sup_12 <- ggplot2::ggplot(rf, ggplot2::aes(environment, frac, fill = environment)) +
  ggplot2::geom_boxplot(outlier.size = 0.6, linewidth = 0.3, colour = "grey25",
                        alpha = 0.85, show.legend = FALSE) +
  ggplot2::facet_wrap(~ pathway, scales = "fixed", nrow = 1,
                      labeller = ggplot2::labeller(pathway = pC_strip)) +
  ggplot2::scale_x_discrete(limits = env_order) +
  ggplot2::scale_fill_manual(values = cols_env) +
  ggplot2::scale_y_log10(breaks = 10^(-6:-3),
                         labels = scales::label_log(),
                         limits = c(1e-6, 3e-3),            # covers 2.9e-6 to 1.5e-3
                         expand = ggplot2::expansion(mult = c(0, 0))) +
  ggplot2::annotation_logticks(sides = "l", size = 0.25,
                               short = grid::unit(0.8, "mm"),
                               mid = grid::unit(1.2, "mm"),
                               long = grid::unit(1.8, "mm")) +
  ggplot2::labs(x = NULL, y = "Curated KO abundance /\nsample total (log scale)") +
  theme_sup_12 +
  ggplot2::theme(axis.text.x = ggplot2::element_text(size = 12, angle = 45, hjust = 1, vjust = 1),
                 axis.text.y = ggplot2::element_text(size = 12))


# pC_sup_12 <- ggplot2::ggplot(rf, ggplot2::aes(environment, frac, fill = environment)) +
#   ggplot2::geom_boxplot(outlier.size = 0.6, linewidth = 0.3, colour = "grey25",
#                         alpha = 0.85, show.legend = FALSE) +
#   ggplot2::facet_wrap(~ pathway, scales = "free_y", nrow = 1,
#                       labeller = ggplot2::labeller(pathway = pC_strip)) +
#   ggplot2::scale_x_discrete(limits = env_order) +
#   ggplot2::scale_fill_manual(values = cols_env) +
#   ggplot2::scale_y_continuous(labels = scales::label_scientific(digits = 1),
#                               expand = ggplot2::expansion(mult = c(0.05, 0.12))) +
#   ggplot2::labs(x = NULL, y = "Curated KO abundance /\nsample total") +
#   theme_sup_12 +
#   ggplot2::theme(axis.text.x = ggplot2::element_text(size = 12, angle = 45,
#                                                      hjust = 1, vjust = 1))

## ---- 13.5 Assemble and export (same size for SVG and PNG) -------------------
figS_new_12 <- (pA_sup_12 | pB_sup_12) / pC_sup_12 +
  patchwork::plot_layout(heights = c(1, 1.15)) +
  patchwork::plot_annotation(tag_levels = "A")

dir.create(out_fig, recursive = TRUE, showWarnings = FALSE)
ggplot2::ggsave(file.path(out_fig, paste0(sup_stem, ".svg")), figS_new_12,
                device = "svg", width = sup_width_in, height = sup_height_in, units = "in")
ggplot2::ggsave(file.path(out_fig, paste0(sup_stem, ".png")), figS_new_12,
                device = "png", width = sup_width_in, height = sup_height_in, units = "in",
                dpi = sup_dpi, bg = "white")
print(figS_new_12)

## Caption notes: Panel A symbols = CheckM2 model (point vs cross; give which is which).
## Panel B dashed line = 50%; if size mapping is off, state the range of n_KO.
## Panel C: strip q = pooled BH q from TEST 5; boxes = Marine, Transient, Freshwater.
