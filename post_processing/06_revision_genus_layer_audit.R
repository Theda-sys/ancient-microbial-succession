# =============================================================================
# 06_revision_genus_layer_audit.R
#
# PURPOSE
#   The third and last layer carrying the degenerate-correlation bug found on
#   2026-11-19: the GENUS-level Stouffer in `01_sedimentology.R` (Fig 1E, the
#   "robust 13" taxa). The MAG layer and the KO -> pathway layer were audited
#   in `05_revision_degenerate_rho_audit.R`; this script does the same for
#   genera, so all three layers are covered.
#
#   THE BUG (identical in all three scripts):
#     `01_sedimentology.R:935`, `04_BackMapMAGs.R:1588`, `04_BackMapFunctions.R:524`
#     filter with  abs(rho_site) < 1.0  "drop degenerate perfect-correlation
#     cases", but cor(method = "spearman") returns 1 - 2.2e-16 for a perfect
#     rank correlation, so the filter never fires. With exact = FALSE the
#     asymptotic P for a perfect correlation on 5 points is 1.12e-23, which
#     becomes z_i ~ 6.5 and dominates the Stouffer sum. The exact two-sided P
#     for |rho| = 1 at n = 5 is 2/120 = 0.0167.
#
#     write_csv(trans_long,     file.path(out_tab, "261119_genus_trans_long.csv"))
#     write_csv(genus_site_cor, file.path(out_tab, "261119_genus_site_cor.csv"))
#     write_csv(stouffer_full,  file.path(out_tab, "261119_genus_stouffer_full.csv"))

# =============================================================================
suppressPackageStartupMessages({
  library(tidyverse)
})

# =============================================================================
# 0. EDIT HERE - every path, threshold and choice this script makes
# =============================================================================

base_dir <- "revision_analyses"
out_tab  <- file.path(base_dir)
out_fig  <- file.path(base_dir, "figures")

trans_long_path <- file.path(out_tab, "261119_genus_trans_long.csv")
site_cor_path   <- file.path(out_tab, "261119_genus_site_cor.csv")
stouffer_path   <- file.path(out_tab, "261119_genus_stouffer_full.csv")   # optional

## Copied from 01_sedimentology.R. Do not change without saying so.
N_PRIMARY   <- 5      # min samples per site for a Spearman        (:934)
N_MIN_SITES <- 2      # min sites to combine by Stouffer           (:939)
N_LM_MIN    <- 8      # min samples for the site-adjusted LM       (:973)
Z_FLOOR     <- 1e-10  # P floor inside the Stouffer sum            (:945)
sig_cut     <- 0.10   # BH significance                            (:967)
padj_method <- "BH"

## This audit's own setting
guard_eps <- 1e-8     # variant 2 drops abs(rho) > 1 - this
pub_n_robust <- 14

cat("=============================================================\n")
cat(" 06_revision_genus_layer_audit.R - settings as used\n")
cat("=============================================================\n")
cat("  layer     : genus (01_sedimentology.R, Fig 1E)\n")
cat("  variants  : (1) as published  (2) guard fixed  (3) exact p\n")
cat("  N_PRIMARY :", N_PRIMARY, "  N_MIN_SITES:", N_MIN_SITES,
    "  N_LM_MIN:", N_LM_MIN, "  BH cut:", sig_cut, "\n\n")

if (!dir.exists(out_fig)) dir.create(out_fig, recursive = TRUE)

hdr <- function(x) cat("\n=============================================================\n  ",
                       x, "\n=============================================================\n")

# =============================================================================
# 1. LOAD AND GUARD
# =============================================================================
hdr("1. LOAD")

if (!file.exists(trans_long_path)) {
  stop("Missing ", basename(trans_long_path), ".\n",
       "  Run these in your 01_sedimentology.R session, then re-run this script:\n",
       '    write_csv(trans_long,     file.path(out_tab, "261119_genus_trans_long.csv"))\n',
       '    write_csv(genus_site_cor, file.path(out_tab, "261119_genus_site_cor.csv"))\n',
       '    write_csv(stouffer_full,  file.path(out_tab, "261119_genus_stouffer_full.csv"))')
}

tl <- read_csv(trans_long_path, show_col_types = FALSE)

need <- c("sample", "taxon", "relAb", "Site_clean", "depth_mid_cm")
missing <- setdiff(need, names(tl))
if (length(missing) > 0)
  stop("261119_genus_trans_long.csv is missing column(s): ",
       paste(missing, collapse = ", "),
       "\n  Columns present: ", paste(names(tl), collapse = ", "))

tl <- tl %>% select(all_of(need))
cat("  trans_long :", nrow(tl), "rows,", n_distinct(tl$taxon), "genera,",
    n_distinct(tl$sample), "Transient samples,",
    n_distinct(tl$Site_clean), "sites\n")

# =============================================================================
# 2. PUBLISHED MACHINERY, COPIED FROM 01_sedimentology.R:922-1005
# =============================================================================

site_cor_variant <- function(df, variant) {
  use_exact <- identical(variant, "exact")
  out <- df %>%
    group_by(Site_clean, taxon) %>%
    summarise(
      n_samples = n_distinct(sample),
      rho_site  = suppressWarnings(
        cor(relAb, depth_mid_cm, method = "spearman", use = "complete.obs")),
      p_site    = suppressWarnings(
        if (use_exact)
          cor.test(relAb, depth_mid_cm, method = "spearman")$p.value
        else
          cor.test(relAb, depth_mid_cm, method = "spearman", exact = FALSE)$p.value),
      .groups = "drop") %>%
    filter(n_samples >= N_PRIMARY, !is.na(rho_site), !is.infinite(rho_site))
  if (identical(variant, "guard")) out %>% filter(abs(rho_site) < 1 - guard_eps)
  else                             out %>% filter(abs(rho_site) < 1.0)
}

stouffer_variant <- function(site_cor_df) {
  site_cor_df %>%
    group_by(taxon) %>%
    filter(n() >= N_MIN_SITES) %>%
    summarise(
      n_sites    = n(),
      sites_used = paste(sort(as.character(Site_clean)), collapse = "+"),
      mean_rho   = tanh(mean(atanh(pmin(pmax(rho_site, -1 + 1e-15), 1 - 1e-15)),
                             na.rm = TRUE)),
      stouffer_z = sum(qnorm(1 - pmax(p_site, Z_FLOOR) / 2) * sign(rho_site),
                       na.rm = TRUE) / sqrt(n()),
      .groups = "drop") %>%
    mutate(stouffer_p = 2 * pnorm(-abs(stouffer_z)),
           p_adj      = p.adjust(stouffer_p, method = padj_method),
           direction  = if_else(mean_rho > 0, "Increases with depth",
                                              "Decreases with depth"))
}

# =============================================================================
# 3. SITE-ADJUSTED LM - identical across variants, so computed once
#    Genus rule: LM over ALL taxa, BH over all, THEN intersect with the
#    Stouffer-significant set of that variant (01_sedimentology.R:993-997).
# =============================================================================
hdr("3. SITE-ADJUSTED LM")

genus_lm <- tl %>%
  group_by(taxon) %>%
  filter(n_distinct(Site_clean) >= N_MIN_SITES, n_distinct(sample) >= N_LM_MIN) %>%
  group_modify(~ {
    fit <- tryCatch(lm(relAb ~ depth_mid_cm + Site_clean, data = .x),
                    error = function(e) NULL)
    if (is.null(fit)) return(tibble(depth_coef = NA_real_, depth_p = NA_real_))
    co <- summary(fit)$coefficients
    if (!"depth_mid_cm" %in% rownames(co))
      return(tibble(depth_coef = NA_real_, depth_p = NA_real_))
    tibble(depth_coef = co["depth_mid_cm", "Estimate"],
           depth_p    = co["depth_mid_cm", "Pr(>|t|)"])
  }) %>% ungroup() %>% filter(!is.na(depth_p)) %>%
  mutate(p_adj_lm = p.adjust(depth_p, method = padj_method))

cat("  taxa testable in the LM:", nrow(genus_lm),
    " | BH < ", sig_cut, ": ", sum(genus_lm$p_adj_lm < sig_cut), "\n", sep = "")

# =============================================================================
# 4. THE THREE VARIANTS
# =============================================================================
hdr("4. VARIANTS")

gen_all <- map_dfr(c("published", "guard", "exact"), function(v) {
  sc <- site_cor_variant(tl, v)
  st <- stouffer_variant(sc)
  sig <- st %>% filter(p_adj < sig_cut) %>% pull(taxon)
  st %>%
    left_join(genus_lm %>% select(taxon, depth_coef, depth_p, p_adj_lm), by = "taxon") %>%
    mutate(variant = v, .before = 1,
           robust = taxon %in% sig & !is.na(p_adj_lm) & p_adj_lm < sig_cut)
})

gen_summary <- gen_all %>% group_by(variant) %>%
  summarise(n_tested = n(),
            n_sig    = sum(p_adj < sig_cut),
            n_robust = sum(robust, na.rm = TRUE),
            sig_increase = sum(p_adj < sig_cut & direction == "Increases with depth"),
            sig_decrease = sum(p_adj < sig_cut & direction == "Decreases with depth"),
            .groups = "drop")
print(as.data.frame(gen_summary))

rob_pub <- gen_all %>% filter(variant == "published", robust) %>% pull(taxon)
for (v in c("guard", "exact")) {
  rv <- gen_all %>% filter(variant == v, robust) %>% pull(taxon)
  cat(sprintf("\n  robust, %-10s: %2d   (lost %d, gained %d)\n",
              v, length(rv), length(setdiff(rob_pub, rv)), length(setdiff(rv, rob_pub))))
  lost <- setdiff(rob_pub, rv)
  if (length(lost) > 0) cat("    lost: ", paste(lost, collapse = ", "), "\n")
}

degen <- site_cor_variant(tl, "published") %>% filter(abs(rho_site) > 1 - guard_eps)
cat(sprintf("\n  degenerate genus-site pairs (guard did not fire): %d, over %d genera\n",
            nrow(degen), n_distinct(degen$taxon)))
if (nrow(degen) > 0) {
  cat("  n_samples at those pairs:\n"); print(table(degen$n_samples))
  cat("  affected genera that are robust as published:",
      sum(unique(degen$taxon) %in% rob_pub), "of", length(rob_pub), "\n")
}

# =============================================================================
# 5. REPRODUCTION CHECKS
# =============================================================================
hdr("5. REPRODUCTION CHECKS")

if (file.exists(site_cor_path)) {
  her_sc <- read_csv(site_cor_path, show_col_types = FALSE)
  mine   <- site_cor_variant(tl, "published")
  cmp <- mine %>% inner_join(her_sc %>% select(Site_clean, taxon, her_rho = rho_site,
                                               her_p = p_site),
                             by = c("Site_clean", "taxon"))
  cat(sprintf("  per-site: matched %d of %d of her rows\n", nrow(cmp), nrow(her_sc)))
  cat(sprintf("  max |rho diff| = %.3g ; max |p diff| = %.3g\n",
              max(abs(cmp$rho_site - cmp$her_rho), na.rm = TRUE),
              max(abs(cmp$p_site  - cmp$her_p),   na.rm = TRUE)))
} else {
  cat("  261119_genus_site_cor.csv not found - per-site check skipped\n")
}

if (file.exists(stouffer_path)) {
  her_st <- read_csv(stouffer_path, show_col_types = FALSE)
  cmp2 <- gen_all %>% filter(variant == "published") %>%
    inner_join(her_st %>% select(taxon, her_z = stouffer_z, her_q = p_adj,
                                 her_robust = robust), by = "taxon")
  cat(sprintf("\n  Stouffer: matched %d of %d of her taxa\n", nrow(cmp2), nrow(her_st)))
  cat(sprintf("  r(recomputed Z, hers) = %.4f ; max |diff| = %.3g\n",
              cor(cmp2$stouffer_z, cmp2$her_z, use = "complete.obs"),
              max(abs(cmp2$stouffer_z - cmp2$her_z), na.rm = TRUE)))
  cat(sprintf("  robust agreement: %d of %d taxa\n",
              sum(cmp2$robust == as.logical(cmp2$her_robust), na.rm = TRUE), nrow(cmp2)))
  cat("  An exact match here is what makes the variant counts trustworthy.\n")
} else {
  cat("\n  261119_genus_stouffer_full.csv not found - Stouffer check skipped.\n")
  cat("  Export it if you want the reproduction verified rather than assumed.\n")
}

# =============================================================================
# 6. RECORDS
# =============================================================================
hdr("6. WRITE")

write_tsv(gen_summary, file.path(out_tab, "DIAG_audit_genus_counts_as_used.tsv"))
write_tsv(gen_all,     file.path(out_tab, "DIAG_audit_genus_all_variants_as_used.tsv"))
write_tsv(degen,       file.path(out_tab, "DIAG_audit_genus_degenerate_pairs_as_used.tsv"))
write_tsv(tibble(taxon = setdiff(rob_pub,
                                 gen_all %>% filter(variant == "exact", robust) %>% pull(taxon))),
          file.path(out_tab, "DIAG_audit_genus_robust_lost_exact_as_used.tsv"))

cat("  4 tables ->", out_tab, "\n")
cat("\n=== 06_revision_genus_layer_audit.R complete ===\n")
