# =============================================================================
# 09_revision_q17_orthogroup_thresholds.R
#
# PURPOSE
#   how were the candidate ancient-enriched orthogroup
#   thresholds chosen? 
# =============================================================================
suppressPackageStartupMessages({
  library(tidyverse)
})

# =============================================================================
# 0. EDIT HERE - every path, threshold and choice this script makes
# =============================================================================

base_dir <- "revision_analyses"
out_tab  <- file.path(base_dir, "ouput_marginal")
out_fig  <- file.path(out_tab, "figures")
of_dir   <- file.path(out_tab, "orthofinder")       # optional, SECTION 3 only

## Copied from 04_orthofinder_MAG.R:45-56. Do not change without saying so.
n_mags_per_lineage <- c(Methanoregula = 4L, UBA8941 = 1L,
                        UBA5829       = 2L, Dependentiae = 3L)
n_refs_per_lineage <- c(Methanoregula = 39L, UBA8941 = 6L,
                        UBA5829       = 28L, Dependentiae = 119L)

## The published setting (04_orthofinder_MAG.R:323-324)
pub_frac <- 0.20
pub_n    <- 2L

## The sweep grid (04_orthofinder_MAG.R:381-386)
grid_frac <- c(0.00, 0.10, 0.20, 0.25, 0.33, 0.50)
grid_n    <- c(1L, 2L, 3L)

## The lineage the manuscript treats as the primary result
focal_lineage <- "Methanoregula"

cat("=============================================================\n")
cat(" 09_revision_q17_orthogroup_thresholds.R - settings as used\n")
cat("=============================================================\n")
cat("  rule      : thresh = max(min_pres_n, ceiling(min_pres_frac * n))\n")
cat("  published : frac =", pub_frac, " min_pres_n =", pub_n, "\n")
cat("  focal     :", focal_lineage, "\n")
cat("  section 3 : optional, needs", of_dir, "\n\n")

if (!dir.exists(out_fig)) dir.create(out_fig, recursive = TRUE)

theme_q17 <- theme_bw(base_size = 11) +
  theme(panel.grid.minor = element_blank(),
        strip.background = element_rect(fill = "grey95", colour = NA),
        legend.position  = "bottom")

hdr <- function(x) cat("\n=============================================================\n  ",
                       x, "\n=============================================================\n")

# =============================================================================
# 1. THE RULE, VERBATIM
# =============================================================================

## 04_orthofinder_MAG.R:338-339
thresh_of <- function(n, min_pres_frac, min_pres_n) {
  max(min_pres_n, ceiling(min_pres_frac * n))
}

# =============================================================================
# 2. SELF-RUNNING: the thresholds, derived
# =============================================================================
hdr("2. THRESHOLDS, DERIVED FROM THE RULE")

lineages <- names(n_mags_per_lineage)

resolved <- expand_grid(lineage = lineages,
                        min_pres_frac = grid_frac,
                        min_pres_n = grid_n) %>%
  mutate(n_anc = unname(n_mags_per_lineage[lineage]),
         n_mod = unname(n_refs_per_lineage[lineage]),
         ## pmax() is the vectorised form of the max() at 04:338-339
         thresh_anc = as.integer(pmax(min_pres_n, ceiling(min_pres_frac * n_anc))),
         thresh_mod = as.integer(pmax(min_pres_n, ceiling(min_pres_frac * n_mod))),
         ## the impossible-threshold guard, 04:342
         impossible = thresh_anc > n_anc,
         label      = sprintf("frac>=%.0f%% | n>=%d", 100 * min_pres_frac, min_pres_n),
         published  = min_pres_frac == pub_frac & min_pres_n == pub_n)

cat("-- the published setting, every lineage --\n")
print(as.data.frame(resolved %>% filter(published) %>%
  select(lineage, n_anc, n_mod, thresh_anc, thresh_mod, impossible)), right = FALSE)

foc <- resolved %>% filter(published, lineage == focal_lineage)
cat(sprintf("\n  %s at the published setting: >= %d of %d ancient MAGs AND < %d of %d modern refs\n",
            focal_lineage, foc$thresh_anc, foc$n_anc, foc$thresh_mod, foc$n_mod))
cat("  The manuscript reports '< 8 / 39'. Reproduced: ",
    foc$thresh_mod == 8L && foc$n_mod == 39L, "\n", sep = "")
cat("  ceiling(", pub_frac, " x ", foc$n_mod, ") = ", ceiling(pub_frac * foc$n_mod),
    "; max(", pub_n, ", that) = ", foc$thresh_mod, "\n", sep = "")
cat("  ceiling(", pub_frac, " x ", foc$n_anc, ") = ", ceiling(pub_frac * foc$n_anc),
    "; max(", pub_n, ", that) = ", foc$thresh_anc,
    "  <- the ancient side is 2 of 4, NOT 4 of 5\n", sep = "")

cat("\n-- how the thresholds move across the whole grid,", focal_lineage, "--\n")
print(as.data.frame(resolved %>% filter(lineage == focal_lineage) %>%
  select(label, thresh_anc, thresh_mod, impossible)), right = FALSE)

cat("\n-- lineages that are testable at all (thresh_anc <= n_anc) --\n")
print(as.data.frame(resolved %>% group_by(lineage) %>%
  summarise(n_anc = first(n_anc),
            settings_possible = sum(!impossible),
            settings_total    = n(),
            possible_at_published = any(published & !impossible),
            .groups = "drop")), right = FALSE)


pA <- resolved %>%
  filter(min_pres_n == pub_n, !impossible) %>%
  select(lineage, min_pres_frac, thresh_anc, thresh_mod, n_anc, n_mod) %>%
  pivot_longer(c(thresh_anc, thresh_mod), names_to = "side", values_to = "thresh") %>%
  mutate(n_total = if_else(side == "thresh_anc", n_anc, n_mod),
         pct     = 100 * thresh / n_total,
         side    = recode(side, thresh_anc = "ancient MAGs",
                                thresh_mod = "modern references")) %>%
  ggplot(aes(100 * min_pres_frac, pct, colour = side, group = side)) +
  geom_vline(xintercept = 100 * pub_frac, linetype = 2,
             colour = "grey50", linewidth = 0.4) +
  geom_line(linewidth = 0.5) + geom_point(size = 2) +
  facet_wrap(~ lineage, scales = "free_y") +
  scale_colour_manual(values = c(`ancient MAGs` = "#D44564",
                                 `modern references` = "#2C6E8F")) +
  labs(x = "Prevalence setting (% of genomes)",
       y = "Resolved threshold as % of that side's genomes", colour = NULL,
       title = "R1 #17: the orthogroup thresholds are derived, not chosen",
       subtitle = paste0("thresh = max(", pub_n,
                         ", ceiling(frac x n));  dashed line = the published ",
                         100 * pub_frac, "%")) +
  theme_q17
ggsave(file.path(out_fig, "pQ17_threshold_derivation.svg"), pA, width = 8, height = 5)
ggsave(file.path(out_fig, "pQ17_threshold_derivation.png"), pA, width = 8, height = 5, dpi = 300)
cat("\n    wrote: pQ17_threshold_derivation.{svg,png}\n")

# =============================================================================
# 3. OPTIONAL: orthogroup counts and the stability sweep
#    Needs the GeneCount tables. Reproduces 04_orthofinder_MAG.R:352-372.
# =============================================================================
hdr("3. ORTHOGROUP COUNTS AND STABILITY (optional)")

gc_files <- if (dir.exists(of_dir))
  list.files(of_dir, pattern = "Orthogroups\\.GeneCount\\.tsv$", full.names = TRUE) else character(0)

if (length(gc_files) == 0) {
  cat("  No GeneCount tables found in", of_dir, "- section skipped.\n")
  cat("  SECTION 2 above is complete on its own and answers R1 #17.\n")
  cat("  To add the orthogroup counts and the stability sweep, copy in:\n")
  cat("    <Lineage>_Orthogroups.GeneCount.tsv, <Lineage>_mags.txt, <Lineage>_refs.txt\n")
  stability <- NULL; og_counts <- NULL
} else {
  classify <- function(gc, mag_ids, ref_ids, min_pres_frac, min_pres_n) {
    n_anc <- length(mag_ids); n_mod <- length(ref_ids)
    t_anc <- thresh_of(n_anc, min_pres_frac, min_pres_n)
    t_mod <- thresh_of(n_mod, min_pres_frac, min_pres_n)
    if (t_anc > n_anc) return(NULL)                               # 04:342
    mat_anc <- as.matrix(gc[, mag_ids, drop = FALSE])
    mat_mod <- as.matrix(gc[, ref_ids, drop = FALSE])
    a <- rowSums(mat_anc > 0, na.rm = TRUE)                       # 04:352
    m <- rowSums(mat_mod > 0, na.rm = TRUE)                       # 04:353
    tibble(Orthogroup = gc$Orthogroup, n_anc_pres = a, n_mod_pres = m,
           thresh_anc = t_anc, thresh_mod = t_mod,
           category = case_when(                                   # 04:361-367
             a >= t_anc & m >= t_mod ~ "shared",
             a >= t_anc & m <  t_mod ~ "ancient_enriched",
             a <  t_anc & m >= t_mod ~ "modern_enriched",
             a >  0     & m == 0     ~ "ancient_only_below_thresh",
             a == 0     & m >  0     ~ "modern_only_below_thresh",
             a >  0     & m >  0     ~ "sub_threshold_both",
             TRUE                    ~ "absent_both"))
  }

  per_lin <- map_dfr(gc_files, function(f) {
    lin <- sub("_Orthogroups\\.GeneCount\\.tsv$", "", basename(f))
    mf <- file.path(of_dir, paste0(lin, "_mags.txt"))
    rf <- file.path(of_dir, paste0(lin, "_refs.txt"))
    if (!file.exists(mf) || !file.exists(rf)) {
      cat("  ", lin, ": missing _mags.txt or _refs.txt - skipped\n"); return(NULL)
    }
    gc <- read_tsv(f, show_col_types = FALSE)
    mags <- readLines(mf); refs <- readLines(rf)
    miss <- setdiff(c(mags, refs), names(gc))
    if (length(miss) > 0) {
      cat("  ", lin, ": IDs missing from GeneCount -", length(miss), "- skipped\n")
      return(NULL)
    }
    expand_grid(min_pres_frac = grid_frac, min_pres_n = grid_n) %>%
      pmap_dfr(function(min_pres_frac, min_pres_n) {
        cl <- classify(gc, mags, refs, min_pres_frac, min_pres_n)
        if (is.null(cl)) return(NULL)
        tibble(lineage = lin, min_pres_frac, min_pres_n,
               n_og = nrow(cl),
               n_ancient_enriched = sum(cl$category == "ancient_enriched"),
               pct_ancient_enriched = 100 * mean(cl$category == "ancient_enriched"),
               n_ancient_only_below = sum(cl$category == "ancient_only_below_thresh"),
               thresh_anc = cl$thresh_anc[1], thresh_mod = cl$thresh_mod[1])
      })
  })

  if (nrow(per_lin) == 0) {
    cat("  Nothing classifiable - section skipped.\n")
    stability <- NULL; og_counts <- NULL
  } else {
    og_counts <- per_lin %>%
      mutate(published = min_pres_frac == pub_frac & min_pres_n == pub_n)
    cat("\n-- at the published setting --\n")
    print(as.data.frame(og_counts %>% filter(published) %>%
      select(lineage, thresh_anc, thresh_mod, n_og, n_ancient_enriched,
             pct_ancient_enriched, n_ancient_only_below)), digits = 3, right = FALSE)

    ## stability as absolute percentage-point range, 04:15
    stability <- og_counts %>%
      filter(min_pres_n == pub_n, min_pres_frac >= 0.10, min_pres_frac <= 0.33) %>%
      group_by(lineage) %>%
      summarise(n_settings = n(),
                pct_min = min(pct_ancient_enriched),
                pct_max = max(pct_ancient_enriched),
                range_pp = pct_max - pct_min, .groups = "drop")
    cat("\n-- stability across frac 10-33% at n >=", pub_n, "(absolute pp range) --\n")
    print(as.data.frame(stability), digits = 3, right = FALSE)
# =============================================================================
# 5. RECORDS
# =============================================================================
hdr("5. WRITE")

write_tsv(resolved, file.path(out_tab, "DIAG_q17_threshold_grid_as_used.tsv"))
if (!is.null(og_counts))
  write_tsv(og_counts, file.path(out_tab, "DIAG_q17_orthogroup_counts_as_used.tsv"))
if (!is.null(stability))
  write_tsv(stability, file.path(out_tab, "DIAG_q17_stability_as_used.tsv"))

cat("  tables ->", out_tab, "\n")
cat("  1 figure ->", out_fig, "\n")
cat("\n=== 09_revision_q17_orthogroup_thresholds.R complete ===\n")
