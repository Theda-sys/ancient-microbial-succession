# =============================================================================
# 03_revision_q23_planctomycetota.R
#
#   is the
#   change depth-associated, or does it track the environmental transition?
#   The editor singled this out as a priority. The manuscript's per-MAG trends
#   are tested against DEPTH only; this script runs the same published test
#   against ENVIRONMENT, on the MAG where the distinction matters most.

#.  reports that UBA1268 sp. JvnMAG-21 (Planctomycetota)
#   DECREASES with depth within the Transient interval (Stouffer Z = -6.42,
#   q = 3.1e-9; linear-model q = 0.037) and reads that as "consistent with
#   modern ecological precedent for freshwater specialization".
#
#
# REQUIRES
#     MAG_backmap_abundance_matrix_RPM.rds   40 x 24
#     MAG_meta.rds                              37 x 11
#     ../ncbi_resubmission/MAG23_manifest_as_used.tsv          23 rows
#
#
#   Within every core, environment is a PERFECT STEP FUNCTION OF DEPTH: the
#   depth ranges of the three classes do not overlap (J1 F 788.5-789.5 /
#   T 790.5-799.5; J3 F 769.5-770.5 / T 771.5-778.0 / M 779.5-780.5;
#   J4 F 766.5-768.5 / T 769.5-773.5 / M 774.5-775.5). No model fitted here
#   can therefore separate "environment" from "depth" as a CAUSE. What it can
#   do is three narrower, still useful things:
#     (a) test whether JvnMAG_21 is actually higher in Freshwater samples,
#         instead of inferring it from a trend inside Transient (TEST 2);
#     (b) test whether the pattern is a STEP at the facies boundaries or a
#         SMOOTH depth gradient (TEST 3) - different shapes, different stories;
#     (c) test whether the pattern repeats in all three cores, whose absolute
#         depths differ by ~20 cm (TEST 4). Repetition across cores is the
#         only evidence here that points at facies rather than at burial.
#   Marine n = 4, and J1 has NO Marine samples. A null for Marine is weak
#   evidence, NOT evidence of absence. Report intervals, not just P.
#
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

focal_mag   <- "JvnMAG_21"   # the Planctomycetota MAG under review (R1 #23)
ref_env     <- "Transient"   # LM reference level; the published focus interval
env_levels  <- c("Marine", "Transient", "Freshwater")  # stratigraphic order, deep -> shallow

## Thresholds below are COPIED from 04_BackMapMAGs.R SECTION 7. Changing one
## means this no longer matches the published analysis - don't, without saying so.
N_PRIMARY   <- 5             # 7.1 - fewest samples per site for a Spearman
N_MIN_SITES <- 2             # 7.2 - fewest sites to combine by Stouffer
N_LM_MIN    <- 8             # 7.3 - fewest samples for the site-adjusted LM
sig_cut     <- 0.10          # 7.2/7.3 - BH significance used throughout
cor_method  <- "spearman"    # 7.1
padj_method <- "BH"          # 7.2/7.3

## ===========================================================================
## ===========================================================================
exact_p <- TRUE              # TRUE = exact small-sample P (adopted fix)
p_tag   <- if (exact_p) "exactP" else "published"   # stamped into the output
                                                    # tables so the two
                                                    # variants cannot
                                                    # overwrite each other

## This script's own additions (not from the published script)
n_perm_free <- 9999          # free within-core permutations (ANTICONSERVATIVE bound)
min_n_group <- 2             # fewest samples per core x env cell for a contrast
conf_level  <- 0.95          # intervals reported throughout

## Values printed in the submitted manuscript, checked against here in TEST 6.
## With exact_p = TRUE the TEST 6 print will NOT match these. That is the
## correction working, not a failure. Leave both values as the record of what
## the submitted manuscript said. TEST 6 only prints; it does not stop().
ms_stouffer_Z <- -6.42       # MS:5121, within-Transient depth trend
ms_lm_q       <- 0.037       # MS:5121

cat("=============================================================\n")
cat(" 03_revision_q23_planctomycetota.R - settings as used\n")
cat("=============================================================\n")
cat("  answers     : R1 #19 and R2 major 6 (depth vs environment) - PRIMARY\n")
cat("                R1 #23 benefits; its lineage-ecology part is TEXT ONLY\n")
cat("  focal MAG   :", focal_mag, "   LM reference:", ref_env, "\n")
cat("  quantity    : raw RPM, untransformed, rpm > 0   (as published)\n")
cat("  machinery   : 04_BackMapMAGs.R SECTION 7, predictor swapped to environment\n")
cat("  N_PRIMARY   :", N_PRIMARY, "  N_MIN_SITES:", N_MIN_SITES,
    "  N_LM_MIN:", N_LM_MIN, "  BH cut:", sig_cut, "\n\n")

if (!dir.exists(out_tab)) dir.create(out_tab, recursive = TRUE)
if (!dir.exists(out_fig)) dir.create(out_fig, recursive = TRUE)

theme_q23 <- theme_bw(base_size = 11) +
  theme(panel.grid.minor = element_blank(),
        strip.background = element_rect(fill = "grey95", colour = NA),
        legend.position  = "bottom")

env_cols <- c(Marine = "#2C6E8F", Transient = "#DFAC5A", Freshwater = "#5C9E6E")

save_q23 <- function(p, name, w = 6.5, h = 4) {
  ggsave(file.path(out_fig, paste0(name, ".svg")), p, width = w, height = h)
  ggsave(file.path(out_fig, paste0(name, ".png")), p, width = w, height = h, dpi = 300)
  cat("    wrote: ", name, ".{svg,png}\n", sep = "")
}

hdr <- function(x) cat("\n=============================================================\n ",
                       x, "\n=============================================================\n")

# =============================================================================
# 1. LOAD AND GUARD
# =============================================================================
hdr("1. LOAD")

rpm  <- readRDS(file.path(helper_dir, "MAG_backmap_abundance_matrix_RPM.rds"))
meta <- readRDS(file.path(out_tab,    "MAG_meta.rds"))
man  <- fread(man_path, sep = "\t", data.table = FALSE)

mag_cols <- setdiff(names(rpm), "sample")

if (nrow(man) != 23)         stop("Manifest must have 23 rows, has ", nrow(man))
if (length(mag_cols) != 23)  stop("RPM matrix must have 23 MAG columns, has ", length(mag_cols))
if (sum(mag_cols %in% man$bin) != 23)
  stop("MAG names do not all match manifest$bin. Do NOT pair by number - fix the key.")

## The MAG <-> FASTA pairing is NOT ordinal (project.md caution). Resolve the
## focal MAG through the manifest's 'bin' column and nowhere else.
focal_row <- man %>% filter(mag_id == focal_mag)
if (nrow(focal_row) != 1) stop("focal_mag '", focal_mag, "' not unique in the manifest.")
focal_bin <- focal_row$bin
if (!focal_bin %in% mag_cols) stop("focal bin not a column of the RPM matrix: ", focal_bin)

cat("  focal MAG      :", focal_mag, "->", focal_bin, "\n")
cat("  GTDB           :", focal_row$gtdb_classification, "\n")
cat("  deposited name :", focal_row$organism_name, " (was: ", focal_row$organism_old, ")\n", sep = "")
cat("  quality        : CheckM2 ", focal_row$checkm2_completeness, "% / ",
    focal_row$checkm2_contamination, "%  (SCG ", focal_row$scg_completeness, "%)\n", sep = "")
cat("  binned FROM    :", focal_row$site, focal_row$environment, "at",
    focal_row$depth_mid_cm, "cm (", focal_row$isolation_source, ")\n")
cat("  Planctomycetota MAGs among the 23 :", sum(man$gtdb_phylum == "Planctomycetota"), "\n")

## Long table, ALL 23 MAGs x 37 libraries, in the published shape:
## raw RPM, untransformed, rpm > 0 (04_BackMapMAGs.R 7.0).
mag_long <- rpm %>%
  pivot_longer(all_of(mag_cols), names_to = "bin", values_to = "rpm") %>%
  inner_join(meta %>% select(sample = sample_dup, site = Site_clean,
                             env = EnvironmentCombined, depth_cm = depth_mid_cm,
                             depth_norm, age = Age_kyrBP_est),
             by = "sample") %>%
  filter(rpm > 0) %>%
  mutate(env   = factor(env, levels = env_levels),
         env_m = relevel(factor(env, levels = env_levels), ref = ref_env),
         ## ordinal score for the Spearman, in stratigraphic order deep -> shallow.
         ## This is the predictor substitution, and the only one.
         env_score = as.integer(factor(env, levels = env_levels)),
         site  = factor(site)) %>%
  arrange(site, depth_cm)

if (n_distinct(mag_long$sample) != 37)
  stop("Joined ", n_distinct(mag_long$sample), " samples, expected 37 - check keys.")
cat("\n  MAG x sample long table :", nrow(mag_long), "non-zero rows,",
    n_distinct(mag_long$sample), "libraries,", n_distinct(mag_long$bin), "MAGs\n")

foc <- mag_long %>% filter(bin == focal_bin)
if (nrow(foc) != 37)
  warning("Focal MAG has ", 37 - nrow(foc), " zero-RPM libraries, dropped by filter(rpm > 0).")
cat("  design (env x core), focal MAG:\n")
print(table(foc$env, foc$site))

# =============================================================================
# 2. PUBLISHED MACHINERY, COPIED VERBATIM FROM 04_BackMapMAGs.R SECTION 7
#    per_site_cor()    = 7.1 :1570
#    stouffer_combine() = 7.2 :1606
#    site_adjusted_lm() = 7.3 :1656, generalised only in WHICH predictor it
#                         takes, so the same function serves depth and env.
# =============================================================================

per_site_cor <- function(df, predictor, min_n = N_PRIMARY) {
  out <- df %>%
    group_by(site, bin) %>%
    summarise(
      n_samples = n_distinct(sample),
      rho_site  = suppressWarnings(
        cor(rpm, .data[[predictor]], method = cor_method, use = "complete.obs")
      ),
      ## Ties block the exact P. suppressWarnings() below would hide the
      ## "Cannot compute exact p-value with ties" warning, so record it.
      ties_site = n_distinct(rpm) < n() ||
                  n_distinct(.data[[predictor]]) < n(),
      p_site    = suppressWarnings(
        ## exact = FALSE WAS THE BUG. See the exact_p block in section 0.
        ## cor.test()'s DEFAULT is exact for small n without ties - that is
        ## the "exact" variant of 05_revision_degenerate_rho_audit.R.
        if (exact_p) {
          cor.test(rpm, .data[[predictor]], method = cor_method)$p.value
        } else {
          cor.test(rpm, .data[[predictor]], method = cor_method, exact = FALSE)$p.value
        }
      ),
      .groups = "drop"
    ) %>%
    filter(
      n_samples >= min_n,
      !is.na(rho_site),
      is.finite(rho_site),
      abs(rho_site) < 1.0   # LEFT AS PUBLISHED. This never fires: cor()
                            # returns 1 - 2.2e-16 for a perfect rank
                            # correlation. Tightening it would DROP the site;
                            # the adopted fix is the exact P instead.
    )

  ## Say out loud what was computed, and where the exact P was unavailable.
  cat(sprintf("  per-site Spearman on '%s': %d site x MAG pairs | P variant = %s | ties in %d pair(s)%s\n",
              predictor, nrow(out), p_tag, sum(out$ties_site),
              if (exact_p && any(out$ties_site))
                " -> those fell back to the ASYMPTOTIC P" else ""))
  out
}

stouffer_combine <- function(site_cor_df, up_label, down_label) {
  site_cor_df %>%
    group_by(bin) %>%
    filter(n() >= N_MIN_SITES) %>%
    summarise(
      n_sites    = n(),
      sites_used = paste(sort(as.character(site)), collapse = "+"),
      mean_rho   = tanh(mean(atanh(rho_site), na.rm = TRUE)),
      stouffer_z = {
        z_i <- qnorm(1 - pmax(p_site, 1e-10) / 2) * sign(rho_site)
        sum(z_i, na.rm = TRUE) / sqrt(n())
      },
      .groups = "drop"
    ) %>%
    mutate(
      stouffer_p = 2 * pnorm(-abs(stouffer_z)),
      p_adj      = p.adjust(stouffer_p, method = padj_method),
      direction  = if_else(mean_rho > 0, up_label, down_label)
    ) %>%
    arrange(p_adj, desc(abs(mean_rho)))
}

site_adjusted_lm <- function(df, predictor, coef_name) {
  df %>%
    group_by(bin) %>%
    filter(n_distinct(site) >= N_MIN_SITES, n_distinct(sample) >= N_LM_MIN) %>%
    group_modify(~ {
      fit <- tryCatch(
        lm(reformulate(c(predictor, "site"), response = "rpm"), data = .x),
        error = function(e) NULL)
      if (is.null(fit)) return(tibble(term_coef = NA_real_, term_p = NA_real_))
      co <- summary(fit)$coefficients
      if (!coef_name %in% rownames(co))
        return(tibble(term_coef = NA_real_, term_p = NA_real_))
      tibble(term_coef = co[coef_name, "Estimate"],
             term_p    = co[coef_name, "Pr(>|t|)"])
    }) %>%
    ungroup() %>%
    filter(!is.na(term_p)) %>%
    mutate(p_adj_lm = p.adjust(term_p, method = padj_method))
}

# =============================================================================
# 3. TEST 1 - descriptive: where does JvnMAG_21 actually sit?
#    RPM only. No derived scale.
# =============================================================================
hdr("TEST 1: RPM of JvnMAG_21 by environment and core")

t1_env <- foc %>% group_by(env) %>%
  summarise(n = n(), median_rpm = median(rpm), IQR_rpm = IQR(rpm),
            min_rpm = min(rpm), max_rpm = max(rpm), mean_rpm = mean(rpm),
            .groups = "drop")
cat("-- pooled across cores (ignores core; see TEST 2 for the adjusted test) --\n")
print(as.data.frame(t1_env), digits = 4)

t1_core <- foc %>% group_by(site, env) %>%
  summarise(n = n(), median_rpm = median(rpm), min_rpm = min(rpm), max_rpm = max(rpm),
            depth_min = min(depth_cm), depth_max = max(depth_cm), .groups = "drop") %>%
  complete(site, env)
cat("\n-- by core x environment (note the non-overlapping depth windows) --\n")
print(as.data.frame(t1_core), digits = 4)

cat("\n  Read this table before any P value. If the core x env medians do not\n")
cat("  rank the same way in all three cores, a pooled environment effect is\n")
cat("  being carried by between-core differences, not by the facies.\n")

# =============================================================================
# 4. TEST 2 - environment effect, on the published machinery
#    (a) per-site Spearman vs env_score + Stouffer, BH across the 23 MAGs
#    (b) site-adjusted LM, lm(rpm ~ env + site), BH across the 23 MAGs
#    (c) robust flag, same rule as the published analysis
# =============================================================================
hdr("TEST 2: environment effect, published machinery, predictor swapped")

env_site_cor <- per_site_cor(mag_long, "env_score")
env_stouffer <- stouffer_combine(env_site_cor,
                                 up_label   = "Increases toward freshwater",
                                 down_label = "Decreases toward freshwater") %>%
  left_join(man %>% select(bin, mag_id, gtdb_phylum, gtdb_genus), by = "bin")

cat(sprintf("  MAG-site tests at n>=%d : %d\n", N_PRIMARY, nrow(env_site_cor)))
cat(sprintf("  Stouffer-combined MAGs  : %d\n", nrow(env_stouffer)))
cat(sprintf("  BH < %.2f               : %d\n", sig_cut, sum(env_stouffer$p_adj < sig_cut)))

cat("\n-- focal MAG, per site --\n")
print(as.data.frame(env_site_cor %>% filter(bin == focal_bin) %>%
                      select(site, n_samples, rho_site, p_site)), digits = 3)
cat("\n-- focal MAG, Stouffer across sites --\n")
print(as.data.frame(env_stouffer %>% filter(bin == focal_bin) %>%
                      select(mag_id, n_sites, sites_used, mean_rho,
                             stouffer_z, stouffer_p, p_adj, direction)), digits = 3)

## (b) site-adjusted LM. Two forms of the same model: the 3-level factor, which
## gives a contrast per environment, and the ordinal score, which gives one df
## directly comparable with the published one-df depth coefficient.
env_lm_fac <- site_adjusted_lm(mag_long, "env_m", paste0("env_m", "Freshwater"))
env_lm_ord <- site_adjusted_lm(mag_long, "env_score", "env_score")

cat(sprintf("\n  MAGs testable in the site-adjusted LM: %d\n", nrow(env_lm_ord)))
cat("\n-- focal MAG, site-adjusted LM --\n")
t2_lm <- bind_rows(
  env_lm_fac %>% filter(bin == focal_bin) %>%
    mutate(model = "lm(rpm ~ env + site), Freshwater vs Transient"),
  env_lm_ord %>% filter(bin == focal_bin) %>%
    mutate(model = "lm(rpm ~ env_score + site), per step toward freshwater")
) %>% select(model, term_coef, term_p, p_adj_lm)
print(as.data.frame(t2_lm), digits = 3)

## Full coefficient table with intervals for the focal MAG (Marine n = 4:
## report the interval, not the P value alone).
m_env_foc <- lm(rpm ~ env_m + site, data = foc)
co <- summary(m_env_foc)$coefficients
ci <- confint(m_env_foc, level = conf_level)
t2_coef <- tibble(term = rownames(co), estimate = co[, 1], se = co[, 2],
                  ci_lo = ci[, 1], ci_hi = ci[, 2], p_value = co[, 4]) %>%
  filter(grepl("^env_m", term)) %>%
  mutate(term = sub("^env_m", "", term), reference = ref_env, .after = term)
cat("\n-- focal MAG, environment contrasts in RPM units (reference =", ref_env, ") --\n")
print(as.data.frame(t2_coef), digits = 4)


sh <- shapiro.test(residuals(m_env_foc))
cat(sprintf("\n  residual diagnostic, lm(rpm ~ env + site): Shapiro W = %.3f, P = %.4f\n",
            sh$statistic, sh$p.value))
cat("  (reported only - the published model form is kept as published)\n")

## (c) robust flag, published rule
foc_robust <- (env_stouffer %>% filter(bin == focal_bin) %>% pull(p_adj)) < sig_cut &
              (env_lm_ord   %>% filter(bin == focal_bin) %>% pull(p_adj_lm)) < sig_cut
cat(sprintf("\n  ROBUST by the published rule (Stouffer BH<%.2f AND LM BH<%.2f): %s\n",
            sig_cut, sig_cut, foc_robust))

pA <- ggplot(foc, aes(env, rpm, fill = env)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.7, width = 0.6) +
  geom_jitter(width = 0.12, height = 0, size = 1.6, shape = 21,
              fill = "grey20", colour = "grey20", alpha = 0.8) +
  facet_wrap(~ site) +
  scale_fill_manual(values = env_cols) +
  labs(x = NULL, y = "JvnMAG_21 abundance (RPM)", fill = NULL,
       title = paste0("TEST 1/2: ", focal_mag, " by environment, within each core")) +
  theme_q23
save_q23(pA, "pQ23_A_abundance_by_env", w = 7, h = 4)

# =============================================================================
# 5. TEST 3 - shape: a STEP at the facies boundaries, or a SMOOTH depth trend?
#    Both models are the published LM form on raw RPM. Only the predictor
#    differs, so this compares fit, not quantity - and not cause (header note).
# =============================================================================
hdr("TEST 3: step at facies boundaries vs smooth depth gradient")

m_null      <- lm(rpm ~ site,                     data = foc)
m_depth     <- lm(rpm ~ depth_cm + site,          data = foc)   # published form
m_depthnorm <- lm(rpm ~ depth_norm + site,        data = foc)
m_env       <- m_env_foc                                        # published form, env
m_both      <- lm(rpm ~ depth_norm + env_m + site, data = foc)

t3_fit <- tibble(
  model  = c("site only", "site + depth_cm (published form)", "site + depth_norm",
             "site + environment", "site + depth_norm + environment"),
  df     = c(length(coef(m_null)), length(coef(m_depth)), length(coef(m_depthnorm)),
             length(coef(m_env)),  length(coef(m_both))),
  AIC    = c(AIC(m_null), AIC(m_depth), AIC(m_depthnorm), AIC(m_env), AIC(m_both)),
  adj_R2 = c(summary(m_null)$adj.r.squared,      summary(m_depth)$adj.r.squared,
             summary(m_depthnorm)$adj.r.squared, summary(m_env)$adj.r.squared,
             summary(m_both)$adj.r.squared)
) %>% mutate(dAIC = AIC - min(AIC))
print(as.data.frame(t3_fit), digits = 4)

a1 <- anova(m_depthnorm, m_both)
a2 <- anova(m_env,       m_both)
t3_nested <- tibble(
  test    = c("environment | site + depth_norm", "depth_norm | site + environment"),
  df_num  = c(a1$Df[2], a2$Df[2]),
  df_den  = c(a1$Res.Df[2], a2$Res.Df[2]),
  F_value = c(a1$F[2], a2$F[2]),
  p_value = c(a1$`Pr(>F)`[2], a2$`Pr(>F)`[2])
)
cat("\n-- nested tests: does each term add anything over the other? --\n")
print(as.data.frame(t3_nested), digits = 3)
cat("\n  Neither term is identifiable as a CAUSE here (see the header note).\n")
cat("  A clearly lower AIC for the step model would say the pattern changes AT\n")
cat("  the facies boundaries; a clearly lower AIC for depth would say it\n")
cat("  changes smoothly through the core, which is the honest reading for #19.\n")

prof <- foc %>% mutate(fit_depth = predict(m_depth), fit_env = predict(m_env))

pB <- ggplot(prof, aes(depth_cm, rpm)) +
  geom_line(aes(y = fit_depth, group = site), colour = "grey45",
            linewidth = 0.5, linetype = 2) +
  geom_step(aes(y = fit_env, group = site), colour = "grey20", linewidth = 0.5) +
  geom_point(aes(fill = env), size = 2.4, shape = 21, colour = "grey20") +
  facet_wrap(~ site, scales = "free_x") +
  scale_fill_manual(values = env_cols) +
  labs(x = "Depth (cm)", y = "JvnMAG_21 abundance (RPM)", fill = NULL,
       title = "TEST 3: dashed = depth fit, solid step = environment fit") +
  theme_q23
save_q23(pB, "pQ23_B_depth_profile_step_vs_smooth", w = 7.5, h = 4)

# =============================================================================
# 6. TEST 4 - does the Freshwater contrast repeat across cores?
#    The cores span different absolute depths, so a repeated direction is the
#    only evidence available that points at facies rather than at burial.
#    Reported in RPM units.
# =============================================================================
hdr("TEST 4: per-core Freshwater vs Transient contrast")

per_core <- foc %>% filter(env %in% c("Freshwater", ref_env)) %>%
  group_by(site) %>%
  filter(sum(env == "Freshwater") >= min_n_group, sum(env == ref_env) >= min_n_group) %>%
  summarise(n_fresh   = sum(env == "Freshwater"),
            n_ref     = sum(env == ref_env),
            diff_rpm  = mean(rpm[env == "Freshwater"]) - mean(rpm[env == ref_env]),
            tt_lo     = t.test(rpm[env == "Freshwater"], rpm[env == ref_env],
                               conf.level = conf_level)$conf.int[1],
            tt_hi     = t.test(rpm[env == "Freshwater"], rpm[env == ref_env],
                               conf.level = conf_level)$conf.int[2],
            tt_p      = t.test(rpm[env == "Freshwater"], rpm[env == ref_env])$p.value,
            median_ratio = median(rpm[env == "Freshwater"]) / median(rpm[env == ref_env]),
            depth_fresh  = paste0(min(depth_cm[env == "Freshwater"]), "-",
                                  max(depth_cm[env == "Freshwater"]), " cm"),
            .groups = "drop") %>%
  mutate(p_adj = p.adjust(tt_p, method = padj_method))

pooled <- tibble(site = "pooled (site-adjusted LM)",
                 n_fresh = sum(foc$env == "Freshwater"), n_ref = sum(foc$env == ref_env),
                 diff_rpm = t2_coef$estimate[t2_coef$term == "Freshwater"],
                 tt_lo    = t2_coef$ci_lo[t2_coef$term == "Freshwater"],
                 tt_hi    = t2_coef$ci_hi[t2_coef$term == "Freshwater"],
                 tt_p     = t2_coef$p_value[t2_coef$term == "Freshwater"],
                 median_ratio = NA_real_, depth_fresh = "all cores", p_adj = NA_real_)

t4 <- bind_rows(per_core, pooled)
print(as.data.frame(t4), digits = 4)

n_same <- sum(sign(per_core$diff_rpm) == sign(pooled$diff_rpm))
cat(sprintf("\n  cores agreeing with the pooled direction: %d of %d\n",
            n_same, nrow(per_core)))
cat("  All three agreeing at different absolute depths would be the strongest\n")
cat("  available argument for a facies effect. Disagreement means the pooled\n")
cat("  estimate is not reproducible across cores and the claim must soften.\n")

pC <- ggplot(t4, aes(diff_rpm, fct_rev(factor(site)))) +
  geom_vline(xintercept = 0, linetype = 2, colour = "grey50") +
  geom_errorbarh(aes(xmin = tt_lo, xmax = tt_hi), height = 0.18, colour = "grey30") +
  geom_point(size = 2.6, shape = 21, fill = env_cols[["Freshwater"]], colour = "grey20") +
  labs(x = paste0("Freshwater - ", ref_env, " (RPM, ", 100 * conf_level, "% CI)"),
       y = NULL, title = "TEST 4: does the Freshwater contrast repeat across cores?") +
  theme_q23
save_q23(pC, "pQ23_C_per_core_contrast", w = 6.5, h = 3.4)

# =============================================================================
# 7. TEST 5 - permutation P that respects the stratigraphic series
#    Samples within a core are a depth series and are NOT exchangeable.
#    (a) CYCLIC shifts within each core: preserves serial autocorrelation.
#        Enumerated exhaustively (12 x 15 x 10 = all distinct arrangements).
#    (b) FREE permutation within core: ignores autocorrelation, so its P is an
#        ANTICONSERVATIVE bound - reported only as the lower limit.
#    Statistic: F for environment after site, from the published LM form.
# =============================================================================
hdr("TEST 5: restricted permutation within core")

f_env <- function(y) {
  a <- anova(lm(y ~ foc$site), lm(y ~ foc$site + foc$env_m))
  a$F[2]
}
F_obs <- f_env(foc$rpm)

idx_by_site <- split(seq_len(nrow(foc)), foc$site)   # foc is sorted by site, depth
n_by_site   <- lengths(idx_by_site)

## (a) exhaustive cyclic shifts
shift_grid <- expand.grid(lapply(n_by_site, function(n) seq_len(n) - 1))
F_cyc <- apply(shift_grid, 1, function(sh) {
  y <- foc$rpm
  for (k in seq_along(idx_by_site)) {
    ii    <- idx_by_site[[k]]
    n     <- length(ii)
    y[ii] <- foc$rpm[ii][(seq_len(n) - 1 + sh[k]) %% n + 1]
  }
  f_env(y)
})
p_cyc <- mean(F_cyc >= F_obs)      # the identity shift is in the enumeration

## (b) free permutation within core
set.seed(1)
F_free <- replicate(n_perm_free, {
  y <- foc$rpm
  for (ii in idx_by_site) y[ii] <- sample(foc$rpm[ii])
  f_env(y)
})
p_free <- (1 + sum(F_free >= F_obs)) / (1 + n_perm_free)

t5 <- tibble(
  scheme     = c("cyclic shifts within core (exhaustive)", "free within core (bound)"),
  n_perm     = c(nrow(shift_grid), n_perm_free),
  F_observed = F_obs,
  p_value    = c(p_cyc, p_free),
  note       = c(paste0("min attainable P = ", signif(1 / nrow(shift_grid), 3)),
                 "anticonservative: ignores depth autocorrelation")
)
print(as.data.frame(t5), digits = 3)

pD <- tibble(F_perm = c(F_cyc, F_free),
             scheme = rep(c("cyclic (series-preserving)", "free (bound)"),
                          c(length(F_cyc), length(F_free)))) %>%
  ggplot(aes(F_perm, fill = scheme)) +
  geom_histogram(bins = 60, alpha = 0.7, position = "identity") +
  geom_vline(xintercept = F_obs, linewidth = 0.6, colour = "grey10") +
  scale_fill_manual(values = c("#2C6E8F", "grey70")) +
  labs(x = "F for environment after site", y = "Permutations", fill = NULL,
       title = sprintf("TEST 5: observed F = %.2f (vertical line)", F_obs)) +
  theme_q23
save_q23(pD, "pQ23_D_permutation_null", w = 6.5, h = 3.8)

# =============================================================================
# 8. TEST 6 - reproduce the published within-Transient depth result
#    Same functions, original predictor (depth_cm), Transient only, so the new
#    environment result sits beside the published depth result like for like.
# =============================================================================
hdr("TEST 6: the published within-Transient depth trend, recomputed")

trans_long <- mag_long %>% filter(env == ref_env)
cat(sprintf("  Transient libraries: %d\n", n_distinct(trans_long$sample)))

dep_site_cor <- per_site_cor(trans_long, "depth_cm")
dep_stouffer <- stouffer_combine(dep_site_cor,
                                 up_label   = "Increases with depth",
                                 down_label = "Decreases with depth") %>%
  left_join(man %>% select(bin, mag_id, gtdb_phylum, gtdb_genus), by = "bin")
dep_lm <- site_adjusted_lm(trans_long, "depth_cm", "depth_cm")

dep_all <- dep_stouffer %>%
  left_join(dep_lm %>% select(bin, term_coef, term_p, p_adj_lm), by = "bin") %>%
  mutate(robust = p_adj < sig_cut & p_adj_lm < sig_cut)

cat(sprintf("  MAG-site tests at n>=%d : %d\n", N_PRIMARY, nrow(dep_site_cor)))
cat(sprintf("  Stouffer-combined MAGs  : %d;  BH < %.2f : %d\n",
            nrow(dep_stouffer), sig_cut, sum(dep_stouffer$p_adj < sig_cut)))
cat(sprintf("  robust (Stouffer + LM)  : %d\n", sum(dep_all$robust, na.rm = TRUE)))

cat("\n-- focal MAG, published test recomputed --\n")
print(as.data.frame(dep_all %>% filter(bin == focal_bin) %>%
                      select(mag_id, n_sites, sites_used, mean_rho, stouffer_z,
                             p_adj, term_coef, p_adj_lm, robust, direction)), digits = 3)
cat(sprintf("\n  manuscript (MS:5121): Stouffer Z = %.2f, linear-model q = %.3f\n",
            ms_stouffer_Z, ms_lm_q))

cat("\n-- all MAGs on the published depth test, top 8 by q --\n")
print(as.data.frame(dep_all %>%
        mutate(focal = bin == focal_bin) %>%
        select(mag_id, gtdb_phylum, gtdb_genus, n_sites, stouffer_z,
               p_adj, p_adj_lm, robust, focal) %>% head(8)), digits = 3)

cat("\n-- the same MAGs on the ENVIRONMENT test, for comparison --\n")
print(as.data.frame(env_stouffer %>%
        mutate(focal = bin == focal_bin) %>%
        select(mag_id, gtdb_phylum, gtdb_genus, n_sites, stouffer_z,
               p_adj, direction, focal) %>% head(8)), digits = 3)

# =============================================================================
# 9. TEST 7 - depth response vs environment response, all 23 MAGs
#    The study-level answer to R1 #19 and R2 major 6: which MAGs track the
#    facies, which track burial depth, and where the focal MAG sits.
#    DEGENERATE FLAG: a per-site Spearman of exactly +/-1 passes the published
#    guard abs(rho_site) < 1.0 because cor() returns 1 - 2.2e-16, and
#    cor.test(exact = FALSE) then returns an absurd asymptotic p (1.1e-23 at
#    n = 5). Those MAGs are marked here and must not be read at face value.
# =============================================================================
hdr("TEST 7: depth response vs environment response, all 23 MAGs")

degen_bins <- dep_site_cor %>%
  group_by(bin) %>%
  summarise(degenerate = any(abs(rho_site) > 1 - 1e-12),
            min_n_at_degenerate = suppressWarnings(min(n_samples[abs(rho_site) > 1 - 1e-12])),
            .groups = "drop")

t7 <- dep_stouffer %>%
  select(bin, mag_id, gtdb_phylum, gtdb_genus,
         Z_depth = stouffer_z, q_depth = p_adj) %>%
  inner_join(env_stouffer %>% select(bin, Z_env = stouffer_z, q_env = p_adj),
             by = "bin") %>%
  left_join(degen_bins, by = "bin") %>%
  mutate(degenerate = replace_na(degenerate, FALSE),
         responds = case_when(
           q_depth < sig_cut & q_env < sig_cut ~ "both",
           q_depth < sig_cut                   ~ "depth only",
           q_env   < sig_cut                   ~ "environment only",
           TRUE                                ~ "neither"),
         focal = bin == focal_bin)

cat("-- how the 23 MAGs partition --\n")
print(as.data.frame(t7 %>% count(responds)), digits = 3)
cat("\n  degenerate per-site correlations (guard did not fire):",
    sum(t7$degenerate), "MAGs\n")
if (any(t7$degenerate))
  print(as.data.frame(t7 %>% filter(degenerate) %>%
          select(mag_id, gtdb_genus, Z_depth, q_depth, min_n_at_degenerate)), digits = 3)
cat("\n-- focal MAG --\n")
print(as.data.frame(t7 %>% filter(focal) %>%
        select(mag_id, Z_depth, q_depth, Z_env, q_env, responds, degenerate)), digits = 3)

pE <- ggplot(t7, aes(Z_depth, Z_env)) +
  geom_hline(yintercept = 0, colour = "grey70", linewidth = 0.4) +
  geom_vline(xintercept = 0, colour = "grey70", linewidth = 0.4) +
  geom_point(aes(fill = responds, shape = degenerate), size = 2.8,
             colour = "grey20", stroke = 0.5) +
  geom_text(data = t7 %>% filter(q_depth < sig_cut | q_env < sig_cut),
            aes(label = mag_id), size = 2.6, vjust = -1.0, check_overlap = TRUE) +
  scale_shape_manual(values = c(`FALSE` = 21, `TRUE` = 24),
                     labels = c("ok", "degenerate rho (do not trust)")) +
  scale_fill_manual(values = c(both = "#8E6FA8", `depth only` = "#DFAC5A",
                               `environment only` = "#5C9E6E", neither = "grey80")) +
  labs(x = "Stouffer Z vs depth (within Transient, as published)",
       y = "Stouffer Z vs environment (all 37 libraries)",
       fill = NULL, shape = NULL,
       title = "TEST 7: depth response vs environment response, 23 MAGs") +
  guides(fill = guide_legend(override.aes = list(shape = 21))) +
  theme_q23
save_q23(pE, "pQ23_E_depth_vs_env_Z", w = 7, h = 5)

# =============================================================================
# 10. RECORDS
# =============================================================================
hdr("10. WRITE")

write_tsv(foc %>% select(sample, site, env, env_score, depth_cm, depth_norm, age, rpm),
          file.path(out_tab, "DIAG_q23_sample_values_as_used.tsv"))
write_tsv(t1_env,       file.path(out_tab, "DIAG_q23_env_summary_as_used.tsv"))
write_tsv(t1_core,      file.path(out_tab, "DIAG_q23_env_core_summary_as_used.tsv"))
write_tsv(env_site_cor, file.path(out_tab, "DIAG_q23_env_per_site_spearman_as_used.tsv"))
## p_variant records which P produced these numbers (y-axis of Fig. S11).
write_tsv(env_stouffer %>% mutate(p_variant = p_tag),
          file.path(out_tab, "DIAG_q23_env_stouffer_all_mags_as_used.tsv"))
write_tsv(t2_coef,      file.path(out_tab, "DIAG_q23_env_lm_contrasts_as_used.tsv"))
write_tsv(t2_lm,        file.path(out_tab, "DIAG_q23_env_lm_focal_as_used.tsv"))
write_tsv(t3_fit,       file.path(out_tab, "DIAG_q23_model_shape_as_used.tsv"))
write_tsv(t3_nested,    file.path(out_tab, "DIAG_q23_model_nested_as_used.tsv"))
write_tsv(t4,           file.path(out_tab, "DIAG_q23_per_core_contrast_as_used.tsv"))
write_tsv(t5,           file.path(out_tab, "DIAG_q23_permutation_as_used.tsv"))
## The filename carries p_tag. With exact_p = TRUE these are NOT the
## published numbers and must not overwrite the published reproduction:
##   exact_p = FALSE -> DIAG_q23_published_depth_recomputed_as_used.tsv
##   exact_p = TRUE  -> DIAG_q23_exactP_depth_recomputed_as_used.tsv
write_tsv(dep_all %>% mutate(p_variant = p_tag),
          file.path(out_tab,
                    sprintf("DIAG_q23_%s_depth_recomputed_as_used.tsv", p_tag)))
write_tsv(dep_site_cor, file.path(out_tab, "DIAG_q23_depth_per_site_spearman_as_used.tsv"))
## Source table for Supplementary Table S31 and Supplementary Fig. S11.
## p_variant stops the supplement being built from the wrong variant.
write_tsv(t7 %>% mutate(p_variant = p_tag),
          file.path(out_tab, "DIAG_q23_depth_vs_env_Z_as_used.tsv"))

## Figure -> source table index (standing rule). Replace the pQ23 rows only.
fig_idx_path <- file.path(out_tab, "FIGURE_SOURCE_TABLES.tsv")
new_idx <- tibble(
  figure       = c("pQ23_A_abundance_by_env", "pQ23_B_depth_profile_step_vs_smooth",
                   "pQ23_C_per_core_contrast", "pQ23_D_permutation_null",
                   "pQ23_E_depth_vs_env_Z"),
  source_table = c("DIAG_q23_env_core_summary_as_used.tsv",
                   "DIAG_q23_sample_values_as_used.tsv",
                   "DIAG_q23_per_core_contrast_as_used.tsv",
                   "DIAG_q23_permutation_as_used.tsv",
                   "DIAG_q23_depth_vs_env_Z_as_used.tsv"),
  panel_of     = c(rep("response letter only (R1 #19, #23, R2 major 6)", 4),
                   "manuscript supplement (R1 #19, R2 major 6)")
)
if (file.exists(fig_idx_path)) {
  old_idx <- read_tsv(fig_idx_path, show_col_types = FALSE) %>%
    filter(!grepl("^pQ23", figure))
  write_tsv(bind_rows(old_idx, new_idx), fig_idx_path)
} else {
  write_tsv(new_idx, fig_idx_path)
}

# =============================================================================
# 11. FIGURE POLISH (append at bottom; styling only, no analytical changes)
#     Requires: ggplot2, dplyr, forcats, ggrepel (ggrepel replaces check_overlap)
# =============================================================================
suppressPackageStartupMessages({ library(ggrepel) })

## ---- 11.0 Settings -------------------------------------------------------
font_family <- ""      # "" = device default; set e.g. "Helvetica" or "Arial" if installed
# [NEEDS CONFIRMATION: font available on Mac AND on Slurm/Linux]
txt_pt      <- 12      # axis ticks, axis titles, legend, facet labels
lab_pt      <- 12      # MAG labels inside pE (lower if crowded at final size)
pt_to_mm    <- 25.4 / 72.27          # ggplot2::.pt reciprocal for geom_text size

env_order <- c("Marine", "Transient", "Freshwater")
cols_env  <- c(Marine = "#CD5C5C", Transient = "#71797E", Freshwater = "#4682B4")

## Test-7 categories get a palette that does NOT reuse the environment colours,
## so "environment only" cannot be read as "Freshwater". Okabe-Ito based.
cols_resp <- c(both = "#CC79A7", `depth only` = "#E69F00",
               `environment only` = "#009E73", neither = "white")
shp_resp  <- c(`FALSE` = 21, `TRUE` = 24)   # circle = ok, triangle = degenerate

theme_ms <- theme_classic(base_size = txt_pt, base_family = font_family) +
  theme(
    text             = element_text(size = txt_pt, family = font_family),
    axis.text        = element_text(size = txt_pt, colour = "black"),
    axis.title       = element_text(size = txt_pt),
    legend.text      = element_text(size = txt_pt),
    legend.title     = element_text(size = txt_pt),
    strip.text       = element_text(size = txt_pt),
    strip.background = element_blank(),
    panel.grid.major = element_line(colour = "grey92", linewidth = 0.3),
    panel.grid.minor = element_blank(),
    axis.line        = element_line(linewidth = 0.4),
    legend.position  = "bottom",
    plot.title       = element_blank()          # no titles; use the caption
  )

## ---- 11.1 n per core (focal MAG, libraries with rpm > 0 as analysed) -----
foc <- foc %>% mutate(env = factor(env, levels = env_order))
n_core    <- foc %>% count(site)
core_lab  <- setNames(paste0(n_core$site, " (n = ", n_core$n, ")"),
                      as.character(n_core$site))
core_lab_fn <- as_labeller(core_lab)

## ---- 11.2 pA: abundance by environment within core -----------------------
pA <- ggplot(foc, aes(env, rpm, fill = env)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.6, width = 0.6, linewidth = 0.4) +
  geom_jitter(width = 0.12, height = 0, size = 1.8, shape = 21,
              fill = "grey20", colour = "white", stroke = 0.3, alpha = 0.9) +
  facet_wrap(~ site, labeller = labeller(site = core_lab_fn)) +
  scale_fill_manual(values = cols_env, breaks = env_order, guide = "none") +
  scale_x_discrete(drop = FALSE) +                 # keeps empty J1 Marine slot
  labs(x = NULL, y = "JvnMAG_21 abundance (RPM)") +
  theme_ms +
  theme(axis.text.x = element_text(angle = 30, hjust = 1))
save_q23(pA, "261127_pQ23_A_abundance_by_env", w = 7.5, h = 4)

## ---- 11.3 pB: depth profile, step vs smooth fit ---------------------------
prof <- foc %>% mutate(fit_depth = predict(m_depth), fit_env = predict(m_env))
pB <- ggplot(prof, aes(depth_cm, rpm)) +
  geom_line(aes(y = fit_depth, group = site), colour = "grey45",
            linewidth = 0.5, linetype = 2) +
  geom_step(aes(y = fit_env, group = site), colour = "grey20", linewidth = 0.5) +
  geom_point(aes(fill = env), size = 2, shape = 21, colour = "grey20") +
  facet_wrap(~ site, scales = "free_x", labeller = labeller(site = core_lab_fn)) +
  scale_fill_manual(values = cols_env, breaks = env_order, drop = FALSE) +
  scale_x_continuous(guide = guide_axis(check.overlap = TRUE)) +
  labs(x = "Depth (cm)", y = "JvnMAG_21 abundance (RPM)", fill = NULL) +
  theme_ms
save_q23(pB, "261127_pQ23_B_depth_profile_step_vs_smooth", w = 10, h = 4.5)
## Caption: dashed = site + depth_cm fit; solid step = site + environment fit.

## ---- 11.4 pC: per-core Freshwater - Transient contrast ---------------------
t4_plot <- t4 %>%
  mutate(row_lab = paste0(site, " (n = ", n_fresh, " vs ", n_ref, ")"),
         row_lab = fct_rev(fct_inorder(row_lab)))
pC <- ggplot(t4_plot, aes(diff_rpm, row_lab)) +
  geom_vline(xintercept = 0, linetype = 2, colour = "grey50", linewidth = 0.4) +
  geom_linerange(aes(xmin = tt_lo, xmax = tt_hi), colour = "grey30",
                 linewidth = 0.5, orientation = "y") +
  geom_point(size = 3, shape = 21, fill = cols_env[["Freshwater"]], colour = "grey20") +
  labs(x = paste0("Freshwater \u2212 ", ref_env, " (RPM, ", 100 * conf_level, "% CI)"),
       y = NULL) +
  theme_ms
save_q23(pC, "261127_pQ23_C_per_core_contrast", w = 7.5, h = 3.4)
## Caption: n = Freshwater vs Transient samples. Per-core intervals are Welch
## t-test CIs; the pooled row is the site-adjusted LM CI.

## ---- 11.5 pD: permutation null --------------------------------------------
perm_df <- tibble(F_perm = c(F_cyc, F_free),
                  scheme = rep(c("Cyclic shifts (series-preserving)",
                                 "Free permutation (anticonservative bound)"),
                               c(length(F_cyc), length(F_free))))
pD <- ggplot(perm_df, aes(F_perm, fill = scheme)) +
  geom_histogram(bins = 60, alpha = 0.7, position = "identity", colour = NA) +
  geom_vline(xintercept = F_obs, linewidth = 0.6, colour = "black") +
  scale_fill_manual(values = c("#0072B2", "grey70")) +
  labs(x = "F for environment after site", y = "Permutations", fill = NULL) +
  guides(fill = guide_legend(nrow = 2)) +
  theme_ms
save_q23(pD, "261127_pQ23_D_permutation_null", w = 6.5, h = 4)
## Caption: vertical line = observed F (give value from t5).

## ---- 11.6 pE: Test 7, depth Z vs environment Z -----------------------------
t7 <- t7 %>% mutate(responds = factor(responds, levels = names(cols_resp)))
lab_df <- t7 %>% filter(q_depth < sig_cut | q_env < sig_cut)

pE <- ggplot(t7, aes(Z_depth, Z_env)) +
  geom_hline(yintercept = 0, colour = "grey70", linewidth = 0.4) +
  geom_vline(xintercept = 0, colour = "grey70", linewidth = 0.4) +
  geom_point(aes(fill = responds, shape = degenerate),
             size = 3.2, colour = "grey20", stroke = 0.5) +
  geom_text_repel(data = lab_df, aes(label = mag_id),
                  size = lab_pt * pt_to_mm, family = font_family,
                  min.segment.length = 0.2, segment.size = 0.3,
                  box.padding = 0.4, max.overlaps = Inf, seed = 1) +
  scale_shape_manual(values = shp_resp,
                     labels = c(`FALSE` = "Per-site \u03C1 valid",
                                `TRUE`  = "Degenerate \u03C1 (do not trust)")) +
  scale_fill_manual(values = cols_resp, drop = FALSE) +
  labs(x = "Stouffer Z vs depth (Transient only)",
       y = "Stouffer Z vs environment (all libraries)",
       fill = NULL, shape = NULL) +
  guides(fill  = guide_legend(order = 1, nrow = 2, override.aes = list(shape = 21, size = 3.2)),
         shape = guide_legend(order = 2, nrow = 2, override.aes = list(fill = "grey80", size = 3.2))) +
  theme_ms
save_q23(pE, "261127_pQ23_E_depth_vs_env_Z", w = 7, h = 5.5)
## Caption: responds = BH q < sig_cut (0.10) for depth, environment, both or neither.
## Focal MAG: highlight by adding it to lab_df if it is not already labelled.

## ---- 11.6 pE: Test 7, depth Z vs environment Z -----------------------------
## Styling only. Uses t7, sig_cut, theme_ms, save_q23, font_family, lab_pt, pt_to_mm

## Legend wording for the degenerate flag (config)
## Default = wording from the script as pasted. The alternative text refers to an
## exact-P patch I have not seen. [NEEDS CONFIRMATION: is that patch in script 03?]
lab_valid <- "Per-site \u03C1 valid"
lab_degen <- "Degenerate \u03C1 (do not trust)"
# lab_valid <- "All per-core \u03C1 < 1"
# lab_degen <- "Exact P applied (per-core \u03C1 = 1 at n = 5)"

pt_resp   <- 2.3     # responders (filled)
pt_neith  <- 1.2     # "neither" crosses
cols_resp <- c(both = "#B54631", `depth only` = "#B57131",
               `environment only` = "#B59D31")
col_neith <- "grey60"

t7 <- t7 %>% mutate(responds = factor(responds, levels = c(names(cols_resp), "neither")))
t7_n <- t7 %>% filter(responds == "neither")
t7_r <- t7 %>% filter(responds != "neither") %>% droplevels()   # drops an empty level, e.g. "both"
lab_df <- t7_r                                                  # label responders only

cat("responder categories present:", paste(levels(t7_r$responds), collapse = ", "), "\n")
cat("neither MAGs flagged degenerate (shown as crosses regardless):",
    sum(t7_n$degenerate), "\n")

pE <- ggplot(mapping = aes(Z_depth, Z_env)) +
  geom_hline(yintercept = 0, colour = "grey80", linewidth = 0.3) +
  geom_vline(xintercept = 0, colour = "grey80", linewidth = 0.3) +
  geom_point(data = t7_n, aes(colour = "Neither"),
             shape = 4, size = pt_neith, stroke = 0.5) +
  geom_point(data = t7_r, aes(fill = responds, shape = degenerate),
             size = pt_resp, colour = "grey20", stroke = 0.4) +
  geom_text_repel(data = lab_df, aes(label = mag_id),
                  size = 3, family = font_family,
                  min.segment.length = 0.2, segment.size = 0.25,
                  segment.colour = "grey50", box.padding = 0.6,
                  point.padding = 0.3, max.overlaps = Inf, seed = 1) +
  scale_fill_manual(values = cols_resp,
                    labels = function(x) tools::toTitleCase(x)) +
  scale_colour_manual(values = c(Neither = col_neith)) +
  scale_shape_manual(values = c(`FALSE` = 21, `TRUE` = 24),
                     labels = c(`FALSE` = lab_valid, `TRUE` = lab_degen)) +
  labs(x = "Stouffer Z vs depth (Transient only)",
       y = "Stouffer Z vs environment (all libraries)",
       fill = NULL, shape = NULL, colour = NULL) +
  guides(fill   = guide_legend(order = 1, nrow = 1,
                               override.aes = list(shape = 21, size = pt_resp)),
         shape  = guide_legend(order = 2, nrow = 1,
                               override.aes = list(fill = "grey80", size = pt_resp)),
         colour = guide_legend(order = 3, nrow = 1,
                               override.aes = list(shape = 4, size = pt_neith))) +
  theme_ms +
  theme(legend.box = "vertical", legend.box.just = "left",
        legend.spacing.y = unit(0, "pt"), legend.margin = margin(0, 0, 0, 0))

save_q23(pE, "261127_pQ23_E_depth_vs_env_Z", w = 5, h = 5)
