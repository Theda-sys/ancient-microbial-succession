# =============================================================================
# 05_revision_degenerate_rho_audit.R
#
# PURPOSE
#   A guard in the published Stouffer pipeline does not fire, and it inflates
#   Stouffer Z and BH q for any feature whose per-site Spearman is numerically
#   perfect. Found 2026-11-19 
#
#   THE BUG, exactly:
#     04_BackMapMAGs.R:1577 and 04_BackMapFunctions.R:521 filter with
#         abs(rho_site) < 1.0     # "drop degenerate perfect-correlation cases"
#     but cor(method = "spearman") returns 1 - 2.2e-16 for a perfect rank
#     correlation, not exactly 1, so the filter never fires. The pair is kept,
#     and because the same call uses cor.test(..., exact = FALSE), the
#     asymptotic p-value for a perfect correlation on 5 points comes back as
#     1.12e-23. In stouffer_combine() that becomes
#         z_i = qnorm(1 - pmax(p, floor)/2) * sign(rho)  ~  -6.5
#     which dominates the sum. The true exact two-sided p for |rho| = 1 at
#     n = 5 is 2/120 = 0.0167, i.e. z_i = 2.39.
#     NOTE the floor differs between the two pipelines: 1e-10 for MAGs
#     (04_BackMapMAGs.R:1617), .Machine$double.eps for KOs
#     (04_BackMapFunctions.R:540). The KO floor allows |z_i| up to ~8.2.
#
#   WORKED EXAMPLE (JvnMAG_21, the MAG in MS:5121, checked 2026-11-19):
#     J1  n=10  rho = -0.539  p = 0.108     z_i = -1.609   (not significant)
#     J3  n= 9  rho = -0.869  p = 0.00234   z_i = -3.044
#     J4  n= 5  rho = -1.000  p = 1.12e-23  z_i = -6.467   <- degenerate
#     published  Z = -6.420, q = 3.13e-09   (reproduces MS:5121 exactly)
#     exact-p    Z = -4.07,  P = 4.7e-05
#     guard-fixed (J4 dropped, 2 sites) Z = -3.29, P = 0.0010
#   The direction and significance survive. The reported magnitude does not.
#
# WHAT THIS SCRIPT DOES
#   Recomputes the per-site Spearman -> Stouffer -> BH -> site-adjusted-LM
#   chain three ways, for MAGs and for KOs, and reports how the headline
#   counts move:
#     (1) as published  - her code, verbatim, bug included
#     (2) guard fixed   - abs(rho_site) < 1 - guard_eps, as intended
#     (3) exact p       - cor.test() default (exact for small n, no ties)
# REQUIRES
#   MAG_backmap_abundance_matrix_RPM.rds   40 x 24
#   ko_matrix_density.csv                  23 x 3491
#   KO_withinSite_Stouffer.csv           3478 x 17  (published)
#   MAG_meta.rds                              37 x 11
#   MAG23_manifest_as_used.tsv          23 rows
#
# RUNTIME
#   The KO pass runs ~3,490 KOs x 3 cores of cor.test twice. Expect 1-3 min.
# =============================================================================
suppressPackageStartupMessages({
  library(tidyverse); library(data.table)
})

# =============================================================================
# 0. EDIT HERE - every path, threshold and choice this script makes
# =============================================================================

base_dir   <- "revision_analyses"
helper_dir <- file.path(base_dir, "helper_not_on_git")
out_tab    <- file.path(base_dir)
out_fig    <- file.path(base_dir, "figures")
man_path   <- file.path(base_dir, "MAG23_manifest_as_used.tsv")

focus_env   <- "Transient"   # the published focus interval for both pipelines
focal_mag   <- "JvnMAG_21"   # the MAG quoted in MS:5121

## Copied from the published scripts. Do not change without saying so.
N_PRIMARY   <- 5                      # MAGs: min samples per site  (MAGs :1570)
KO_N_PRES   <- 5                      # KOs : min "present" per site (KOs  :524)
KO_PRES_Q   <- 0.25                   # KOs : present = abund > this quantile (:497)
N_MIN_SITES <- 2                      # both: min sites to combine  (:1612 / :533)
N_LM_MIN    <- 8                      # both: min samples for the LM (:1658 / :585)
MAG_Z_FLOOR <- 1e-10                  # MAGs: p floor in Stouffer    (:1617)
KO_Z_FLOOR  <- .Machine$double.eps    # KOs : p floor in Stouffer    (:540)
min_prev    <- 3                      # KOs : prevalence filter      (:146-149)
sig_cut     <- 0.10                   # both: BH significance
padj_method <- "BH"

## This audit's own setting
guard_eps  <- 1e-8    # variant (2): treat abs(rho) > 1 - this as degenerate.
                      # 1e-8 is far above the 2.2e-16 representation error and
                      # far below any attainable Spearman value at n <= 15.

cat("=============================================================\n")
cat(" 05_revision_degenerate_rho_audit.R - settings as used\n")
cat("=============================================================\n")
cat("  focus_env :", focus_env, "   focal MAG:", focal_mag, "\n")
cat("  guard_eps :", guard_eps, "  (variant 2 drops abs(rho) > 1 - this)\n")
cat("  variants  : (1) as published  (2) guard fixed  (3) exact p\n\n")

if (!dir.exists(out_tab)) dir.create(out_tab, recursive = TRUE)
if (!dir.exists(out_fig)) dir.create(out_fig, recursive = TRUE)

theme_aud <- theme_bw(base_size = 11) +
  theme(panel.grid.minor = element_blank(),
        strip.background = element_rect(fill = "grey95", colour = NA),
        legend.position  = "bottom")

hdr <- function(x) cat("\n=============================================================\n ",
                       x, "\n=============================================================\n")

# =============================================================================
# 1. LOAD
# =============================================================================
hdr("1. LOAD")

rpm   <- readRDS(file.path(helper_dir, "MAG_backmap_abundance_matrix_RPM.rds"))
meta  <- readRDS(file.path(out_tab,    "MAG_meta.rds"))
dens  <- read.csv(file.path(helper_dir, "ko_matrix_density.csv"), check.names = FALSE)
pub   <- read.csv(file.path(helper_dir, "KO_withinSite_Stouffer.csv"))
man   <- fread(man_path, sep = "\t", data.table = FALSE)

mag_cols <- setdiff(names(rpm), "sample")
ko_cols  <- setdiff(names(dens), "bin")

if (nrow(man) != 23)        stop("Manifest must have 23 rows, has ", nrow(man))
if (sum(mag_cols %in% man$bin) != 23)
  stop("MAG names do not all match manifest$bin. Do NOT pair by number.")

focal_bin <- man$bin[man$mag_id == focal_mag]
cat("  focal MAG :", focal_mag, "->", focal_bin, "\n")
cat("  published KO Stouffer table :", nrow(pub), "rows\n")

sample_meta <- meta %>%
  select(sample = sample_dup, site = Site_clean,
         env = EnvironmentCombined, depth_cm = depth_mid_cm)

# =============================================================================
# 2. THE THREE VARIANTS, AS ONE FUNCTION
# =============================================================================

## variant: "published" | "guard" | "exact"
site_cor_variant <- function(df, value_col, min_n_col, min_n, variant) {
  use_exact <- identical(variant, "exact")
  out <- df %>%
    group_by(site, feature) %>%
    summarise(
      n_samples = n_distinct(sample),
      n_keep    = .data[[min_n_col]][1],
      rho_site  = suppressWarnings(
        cor(.data[[value_col]], depth_cm, method = "spearman", use = "complete.obs")),
      p_site    = suppressWarnings(
        if (use_exact)
          cor.test(.data[[value_col]], depth_cm, method = "spearman")$p.value
        else
          cor.test(.data[[value_col]], depth_cm, method = "spearman", exact = FALSE)$p.value),
      .groups = "drop") %>%
    filter(n_keep >= min_n, !is.na(rho_site), is.finite(rho_site))
  ## the guard, as written vs as intended
  if (identical(variant, "guard")) out %>% filter(abs(rho_site) < 1 - guard_eps)
  else                             out %>% filter(abs(rho_site) < 1.0)
}

stouffer_variant <- function(site_cor_df, z_floor) {
  site_cor_df %>%
    group_by(feature) %>%
    filter(n() >= N_MIN_SITES) %>%
    summarise(
      n_sites    = n(),
      mean_rho   = tanh(mean(atanh(pmin(pmax(rho_site, -1 + 1e-15), 1 - 1e-15)),
                             na.rm = TRUE)),
      stouffer_z = sum(qnorm(1 - pmax(p_site, z_floor) / 2) * sign(rho_site),
                       na.rm = TRUE) / sqrt(n()),
      .groups = "drop") %>%
    mutate(stouffer_p = 2 * pnorm(-abs(stouffer_z)),
           p_adj      = p.adjust(stouffer_p, method = padj_method))
}

# =============================================================================
# 3. MAG SIDE - 23 MAGs, Transient only, raw RPM (04_BackMapMAGs.R SECTION 7)
# =============================================================================
hdr("3. MAG SIDE")

mag_long <- rpm %>%
  pivot_longer(all_of(mag_cols), names_to = "feature", values_to = "value") %>%
  inner_join(sample_meta, by = "sample") %>%
  filter(value > 0, env == focus_env) %>%
  group_by(site, feature) %>% mutate(n_samp = n_distinct(sample)) %>% ungroup()

mag_res <- map_dfr(c("published", "guard", "exact"), function(v) {
  sc <- site_cor_variant(mag_long, "value", "n_samp", N_PRIMARY, v)
  stouffer_variant(sc, MAG_Z_FLOOR) %>% mutate(variant = v, .before = 1)
})

## site-adjusted LM is identical across variants - lm(rpm ~ depth_cm + site)
mag_lm <- mag_long %>%
  group_by(feature) %>%
  filter(n_distinct(site) >= N_MIN_SITES, n_distinct(sample) >= N_LM_MIN) %>%
  group_modify(~ {
    fit <- tryCatch(lm(value ~ depth_cm + site, data = .x), error = function(e) NULL)
    if (is.null(fit)) return(tibble(depth_p = NA_real_))
    co <- summary(fit)$coefficients
    if (!"depth_cm" %in% rownames(co)) return(tibble(depth_p = NA_real_))
    tibble(depth_p = co["depth_cm", "Pr(>|t|)"])
  }) %>% ungroup() %>% filter(!is.na(depth_p)) %>%
  mutate(p_adj_lm = p.adjust(depth_p, method = padj_method))

mag_summary <- mag_res %>%
  left_join(mag_lm %>% select(feature, p_adj_lm), by = "feature") %>%
  mutate(robust = p_adj < sig_cut & p_adj_lm < sig_cut) %>%
  group_by(variant) %>%
  summarise(n_tested = n(), n_sig = sum(p_adj < sig_cut),
            n_robust = sum(robust, na.rm = TRUE), .groups = "drop")
cat("-- counts across the 23 MAGs --\n")
print(as.data.frame(mag_summary))

mag_focal <- mag_res %>% filter(feature == focal_bin) %>%
  left_join(mag_lm %>% select(feature, p_adj_lm), by = "feature") %>%
  select(variant, n_sites, mean_rho, stouffer_z, stouffer_p, p_adj, p_adj_lm)
cat("\n--", focal_mag, "under each variant (MS:5121 reports Z = -6.42, q = 3.13e-09) --\n")
print(as.data.frame(mag_focal), digits = 3)

# =============================================================================
# 4. KO SIDE - rebuild ko_sample_mat, then 04_BackMapFunctions.R SECTION 6
#    Rebuild cited at 04:131 (projection), :137-141 (zero variance),
#    :146-149 (prevalence). 01_revision_q1.R found this gives 3,490 KOs
#    where the published Stouffer table has 3,478 - the difference arises at
#    the n_present >= 5 stage, not here. Reported below, not silently fixed.
# =============================================================================
hdr("4. KO SIDE")

rownames(dens) <- dens$bin
common <- intersect(dens$bin, mag_cols)
M  <- as.matrix(rpm[, common]); rownames(M) <- rpm$sample
D  <- as.matrix(dens[common, ko_cols])
ks <- (M %*% D)[rownames(M) %in% meta$sample_dup, , drop = FALSE]     # 04:131
ks <- ks[, apply(ks, 2, var) > 0, drop = FALSE]                      # 04:137-141
ks <- ks[, colSums(ks > 0) >= min_prev, drop = FALSE]                # 04:146-149
cat("  rebuilt ko_sample_mat:", nrow(ks), "samples x", ncol(ks), "KOs\n")

trans_samples <- sample_meta$sample[sample_meta$env == focus_env]
ko_long <- as.data.frame(ks[rownames(ks) %in% trans_samples, , drop = FALSE]) %>%
  rownames_to_column("sample") %>%
  pivot_longer(-sample, names_to = "feature", values_to = "value") %>%
  inner_join(sample_meta, by = "sample") %>%
  group_by(feature) %>%
  mutate(present = value > quantile(value, KO_PRES_Q)) %>%            # 04:497
  group_by(site, feature) %>%
  mutate(n_pres = sum(present)) %>% ungroup()
cat("  KO x Transient long table:", nrow(ko_long), "rows,",
    n_distinct(ko_long$feature), "KOs\n")

ko_res <- map_dfr(c("published", "guard", "exact"), function(v) {
  cat("    variant:", v, "...\n")
  sc <- site_cor_variant(ko_long, "value", "n_pres", KO_N_PRES, v)
  stouffer_variant(sc, KO_Z_FLOOR) %>% mutate(variant = v, .before = 1)
})

## Site-adjusted LM, KO form (04_BackMapFunctions.R:583-620). THREE details
## of her chain that are easy to get wrong, and that a first version of this
## script DID get wrong (178 robust instead of 276):
##   1. the LM is run ONLY on the Stouffer-significant KOs (:584), so
##   2. p_adj_lm is BH over THAT SUBSET, not over all tested KOs, and
##   3. robust additionally requires direction_agree (:610-621).
## Because each variant has its own significant set, the LM subset and its BH
## denominator are recomputed per variant. That is her chain, applied three times.
ko_lm_for <- function(sig_features) {
  ko_long %>%
    filter(feature %in% sig_features) %>%
    group_by(feature) %>%
    filter(n_distinct(site) >= N_MIN_SITES, n() >= N_LM_MIN) %>%
    group_modify(~ {
      fit <- tryCatch(lm(log1p(value) ~ depth_cm + site, data = .x),
                      error = function(e) NULL)
      if (is.null(fit)) return(tibble(depth_coef = NA_real_, depth_p = NA_real_))
      co <- summary(fit)$coefficients
      if (!"depth_cm" %in% rownames(co))
        return(tibble(depth_coef = NA_real_, depth_p = NA_real_))
      tibble(depth_coef = co["depth_cm", "Estimate"],
             depth_p    = co["depth_cm", "Pr(>|t|)"])
    }) %>% ungroup() %>% filter(!is.na(depth_p)) %>%
    mutate(p_adj_lm = p.adjust(depth_p, method = padj_method))
}

ko_full <- map_dfr(c("published", "guard", "exact"), function(v) {
  st  <- ko_res %>% filter(variant == v)
  sig <- st %>% filter(p_adj < sig_cut) %>% pull(feature)
  lm_v <- ko_lm_for(sig)
  st %>%
    left_join(lm_v %>% select(feature, depth_coef, depth_p, p_adj_lm), by = "feature") %>%
    mutate(
      direction       = if_else(mean_rho > 0, "Increases with depth", "Decreases with depth"),
      lm_direction    = if_else(depth_coef > 0, "Increases with depth", "Decreases with depth"),
      direction_agree = direction == lm_direction,
      robust = feature %in% sig &
               !is.na(p_adj_lm) & p_adj_lm < sig_cut &
               !is.na(direction_agree) & direction_agree)
})

ko_summary <- ko_full %>% group_by(variant) %>%
  summarise(n_tested = n(), n_sig = sum(p_adj < sig_cut),
            n_robust = sum(robust, na.rm = TRUE), .groups = "drop")
cat("\n-- counts across KOs (manuscript reports 3,478 tested, 276 robust) --\n")
print(as.data.frame(ko_summary))
cat("\n  SANITY CHECK: the 'published' row must reproduce 3,478 tested and\n")
cat("  276 robust. If n_robust is not 276, this chain does not match\n")
cat("  04_BackMapFunctions.R:583-621 and the variant counts are NOT usable.\n")

## Which KOs are affected, and do they leave the robust set?
rob_pub <- ko_full %>% filter(variant == "published", robust) %>% pull(feature)
rob_grd <- ko_full %>% filter(variant == "guard",     robust) %>% pull(feature)
rob_exa <- ko_full %>% filter(variant == "exact",     robust) %>% pull(feature)

cat(sprintf("\n  robust, as published : %d\n", length(rob_pub)))
cat(sprintf("  robust, guard fixed  : %d   (lost %d, gained %d)\n",
            length(rob_grd), length(setdiff(rob_pub, rob_grd)),
            length(setdiff(rob_grd, rob_pub))))
cat(sprintf("  robust, exact p      : %d   (lost %d, gained %d)\n",
            length(rob_exa), length(setdiff(rob_pub, rob_exa)),
            length(setdiff(rob_exa, rob_pub))))

degenerate_kos <- site_cor_variant(ko_long, "value", "n_pres", KO_N_PRES, "published") %>%
  filter(abs(rho_site) > 1 - guard_eps)
cat(sprintf("\n  degenerate KO-site pairs (guard did not fire): %d, over %d KOs\n",
            nrow(degenerate_kos), n_distinct(degenerate_kos$feature)))
cat("  n_samples at those pairs:\n")
print(table(degenerate_kos$n_samples))

xcheck <- ko_full %>% filter(variant == "published") %>%
  inner_join(pub %>% select(feature = KO, pub_z = stouffer_z, pub_q = p_adj),
             by = "feature")
cat(sprintf("\n  cross-check vs published CSV: %d KOs matched of %d published\n",
            nrow(xcheck), nrow(pub)))
if (nrow(xcheck) > 0)
  cat(sprintf("  Pearson r(recomputed Z, published Z) = %.4f;  max |diff| = %.3g\n",
              cor(xcheck$stouffer_z, xcheck$pub_z, use = "complete.obs"),
              max(abs(xcheck$stouffer_z - xcheck$pub_z), na.rm = TRUE)))
cat("  A near-perfect correlation means the rebuild reproduces the published\n")
cat("  chain and the variant counts above can be trusted as like-for-like.\n")

# =============================================================================
# 4b. PATHWAY LAYER - the correction propagates into it
#
#   The pathway test is built FROM the per-KO Stouffer Z:
#       pathway_z = sum(stouffer_z) / sqrt(n())     04_BackMapFunctions.R:773
#   so every inflated KO Z feeds straight into it. This section re-runs her
#   pathway block (:761-786) on each variant's KO results. Copied unchanged:
#     - multi-MAG KOs only, filter(!single_mag)                        (:763)
#     - the 7 uninformative overview maps excluded                     (:756)
#     - n_KO_tested >= 3                                               (:781)
#     - pathway_p = 2*pnorm(-|z|), BH, direction from mean(mean_rho)
# =============================================================================
hdr("4b. PATHWAY LAYER")

overview_maps <- c("map01100", "map01110", "map01120", "map01130",
                   "map01200", "map01210", "map01230")                 # :755

her_map_path <- file.path(out_tab, "261119_pw_ko_specific.csv")
if (file.exists(her_map_path)) {
  pw_ko <- read_csv(her_map_path, show_col_types = FALSE) %>%
    distinct(pathway, KO)
  cat("  KEGG map pw_ko_specific export\n")
} else {
  pw_ko <- read_tsv(file.path(helper_dir, "kegg_pathway_ko.tsv"),
                    col_names = c("pathway", "KO"), show_col_types = FALSE) %>%
    mutate(pathway = sub("^path:", "", pathway), KO = sub("^ko:", "", KO)) %>%
    filter(grepl("^map", pathway), !pathway %in% overview_maps) %>%
    distinct(pathway, KO)
  cat("  KEGG map: FALLBACK (helper_not_on_git/kegg_pathway_ko.tsv) -",
      "a different vintage. Pathway counts will be approximate.\n")
}
cat("            ", nrow(pw_ko), "pairs,", n_distinct(pw_ko$pathway), "pathways\n")

single_mag_tbl <- pub %>% select(feature = KO, single_mag)
cat("  single_mag taken from the published table:",
    sum(single_mag_tbl$single_mag), "of", nrow(single_mag_tbl), "KOs\n")

pw_variant <- function(ko_df) {
  ko_df %>%
    left_join(single_mag_tbl, by = "feature") %>%
    filter(!is.na(single_mag), !single_mag) %>%
    left_join(pw_ko, by = c("feature" = "KO")) %>%
    filter(!is.na(pathway)) %>%
    group_by(pathway) %>%
    summarise(n_KO_tested = n(),
              n_KO_sig    = sum(p_adj < sig_cut),
              n_KO_robust = sum(robust, na.rm = TRUE),
              mean_rho    = mean(mean_rho, na.rm = TRUE),
              pathway_z   = sum(stouffer_z, na.rm = TRUE) / sqrt(n()),
              .groups = "drop") %>%
    mutate(pathway_p = 2 * pnorm(-abs(pathway_z)),
           p_adj_pw  = p.adjust(pathway_p, method = padj_method),
           direction = if_else(mean_rho > 0, "Increases with depth",
                                             "Decreases with depth")) %>%
    filter(n_KO_tested >= 3) %>%
    arrange(p_adj_pw, desc(n_KO_sig))
}

pw_all <- map_dfr(c("published", "guard", "exact"), function(v) {
  pw_variant(ko_full %>% filter(variant == v)) %>% mutate(variant = v, .before = 1)
})

pw_summary <- pw_all %>% group_by(variant) %>%
  summarise(n_pw_tested   = n(),
            n_pw_sig      = sum(p_adj_pw < sig_cut),
            sig_increase  = sum(p_adj_pw < sig_cut & direction == "Increases with depth"),
            sig_decrease  = sum(p_adj_pw < sig_cut & direction == "Decreases with depth"),
            all_increase  = sum(direction == "Increases with depth"),
            all_decrease  = sum(direction == "Decreases with depth"),
            .groups = "drop")
cat("\n-- pathway counts by variant --\n")
print(as.data.frame(pw_summary))

## Direct comparison against her export, where it is present
her_pw_path <- file.path(out_tab, "261119_1KO_pathway_Stouffer.csv")
if (file.exists(her_pw_path)) {
  her_pw <- read.csv(her_pw_path)
  cmp <- pw_all %>% filter(variant == "published") %>%
    inner_join(her_pw %>% select(pathway, her_z = pathway_z, her_q = p_adj_pw),
               by = "pathway")
  cat(sprintf("\n  matched %d of %d pathways against her export\n",
              nrow(cmp), nrow(her_pw)))
  cat(sprintf("  r(recomputed pathway_z, hers) = %.4f;  max |diff| = %.3g\n",
              cor(cmp$pathway_z, cmp$her_z, use = "complete.obs"),
              max(abs(cmp$pathway_z - cmp$her_z), na.rm = TRUE)))
} else {
  cat("\n  her export not found - skipped the direct comparison\n")
}

cat("\n-- pathways that lose significance under each correction --\n")
sig_pub <- pw_all %>% filter(variant == "published", p_adj_pw < sig_cut) %>% pull(pathway)
for (v in c("guard", "exact")) {
  sv <- pw_all %>% filter(variant == v, p_adj_pw < sig_cut) %>% pull(pathway)
  cat(sprintf("  %-10s: %d significant (lost %d, gained %d)\n",
              v, length(sv), length(setdiff(sig_pub, sv)), length(setdiff(sv, sig_pub))))
}

# =============================================================================
# 5. FIGURE - how much Z moves, and for whom
# =============================================================================
hdr("5. FIGURE")

z_shift <- ko_full %>%
  select(variant, feature, stouffer_z) %>%
  pivot_wider(names_from = variant, values_from = stouffer_z) %>%
  mutate(affected = feature %in% degenerate_kos$feature)

pA <- ggplot(z_shift, aes(published, exact, colour = affected)) +
  geom_abline(slope = 1, intercept = 0, linetype = 2, colour = "grey55") +
  geom_point(size = 1.4, alpha = 0.6) +
  scale_colour_manual(values = c(`FALSE` = "grey70", `TRUE` = "#D44564"),
                      labels = c("unaffected", "degenerate rho")) +
  labs(x = "Stouffer Z, as published", y = "Stouffer Z, exact small-n p",
       colour = NULL,
       title = "Where the degenerate-correlation guard changes the answer") +
  theme_aud
ggsave(file.path(out_fig, "pAUDIT_z_published_vs_exact.svg"), pA, width = 6.5, height = 4.5)
ggsave(file.path(out_fig, "pAUDIT_z_published_vs_exact.png"), pA, width = 6.5, height = 4.5, dpi = 300)
cat("    wrote: pAUDIT_z_published_vs_exact.{svg,png}\n")

# =============================================================================
# 6. RECORDS
# =============================================================================
hdr("6. WRITE")

write_tsv(mag_summary,    file.path(out_tab, "DIAG_audit_mag_counts_as_used.tsv"))
write_tsv(mag_focal,      file.path(out_tab, "DIAG_audit_focal_mag_variants_as_used.tsv"))
write_tsv(mag_res,        file.path(out_tab, "DIAG_audit_mag_all_variants_as_used.tsv"))
write_tsv(ko_summary,     file.path(out_tab, "DIAG_audit_ko_counts_as_used.tsv"))
write_tsv(ko_full,        file.path(out_tab, "DIAG_audit_ko_all_variants_as_used.tsv"))
write_tsv(degenerate_kos, file.path(out_tab, "DIAG_audit_degenerate_ko_site_pairs_as_used.tsv"))
write_tsv(tibble(KO = setdiff(rob_pub, rob_exa)),
          file.path(out_tab, "DIAG_audit_robust_kos_lost_exact_as_used.tsv"))
write_tsv(pw_all,         file.path(out_tab, "DIAG_audit_pathway_all_variants_as_used.tsv"))
write_tsv(pw_summary,     file.path(out_tab, "DIAG_audit_pathway_counts_as_used.tsv"))
write_tsv(tibble(KO = setdiff(rob_pub, rob_grd)),
          file.path(out_tab, "DIAG_audit_robust_kos_lost_guard_as_used.tsv"))

cat("  8 tables ->", out_tab, "\n")
cat("  1 figure ->", out_fig, "\n")
cat("\n=== 05_revision_degenerate_rho_audit.R complete ===\n")
