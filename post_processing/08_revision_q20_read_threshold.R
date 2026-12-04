# =============================================================================
# 08_revision_q20_read_threshold.R
#
# PURPOSE
#   < 50,000 prokaryotic reads? Based on
#   rarefaction?" NO we did  a threshold
#   sensitivity analysis across four values already existsNobody has ever read what it produced. This script runs it and
#   reports the outcome.
#
#   If the dbRDA conclusions hold across 10k / 20k / 50k / 100k, the answer to
#   the reviewer becomes "the threshold was not derived from rarefaction curves
#   but tested directly across four values; the conclusions are unchanged" -
#   a strength instead of a concession.
# =============================================================================
suppressPackageStartupMessages({
  library(tidyverse); library(vegan); library(permute)
})

# =============================================================================
# 0. EDIT HERE - every path, threshold and choice this script makes
# =============================================================================

base_dir <- "revision_analyses"
out_tab  <- file.path(base_dir, "ouput_marginal_question")
out_fig  <- file.path(out_tab, "figures")
repo_dir_tables <- "my_tables"

qc_path    <- file.path(out_tab, "261123_qc_manifest.csv")
x_rel_path <- file.path(out_tab, "261123_X_rel_full.rds")

## Copied from 00_qc_depth_correlation.R:488 and 099_statistical_fragility.R:574
sensitivity_thresholds <- c(10000, 20000, 50000, 100000)
min_keep   <- 10     # a threshold is skipped below this many samples (00:496)
n_perm     <- 9999   # 00:503
cap_seed   <- 1      # 00:501
published_threshold <- 50000   # the value the manuscript uses

cat("=============================================================\n")
cat(" 08_revision_q20_read_threshold.R - settings as used\n")
cat("=============================================================\n")
cat("  thresholds :", paste(sensitivity_thresholds, collapse = " / "), "\n")
cat("  published  :", published_threshold, "  permutations:", n_perm,
    "  seed:", cap_seed, "\n\n")

if (!dir.exists(out_fig)) dir.create(out_fig, recursive = TRUE)

theme_q20 <- theme_bw(base_size = 11) +
  theme(panel.grid.minor = element_blank(), legend.position = "bottom")

hdr <- function(x) cat("\n=============================================================\n  ",
                       x, "\n=============================================================\n")

# =============================================================================
# 1. LOAD AND GUARD
# =============================================================================
hdr("1. LOAD")

if (!file.exists(qc_path) || !file.exists(x_rel_path)) {
  stop("Missing input(s).\n",
       "  qc_manifest : ", if (file.exists(qc_path)) "ok" else "MISSING", "\n",
       "  X_rel       : ", if (file.exists(x_rel_path)) "ok" else "MISSING", "\n",
       "  Run these in your 00_qc_depth_correlation.R session, then re-run:\n",
       '    out <- "', out_tab, '"\n',
       '    write_csv(qc_manifest, file.path(out, "261123_qc_manifest.csv"))\n',
       '    saveRDS(X_rel,         file.path(out, "261123_X_rel_full.rds"))')
}

qc    <- read_csv(qc_path, show_col_types = FALSE)
X_rel <- readRDS(x_rel_path)

need <- c("sample", "reads_after_host", "no_data", "Site_clean",
          "EnvironmentCombined", "depth_mid_cm")
missing <- setdiff(need, names(qc))
if (length(missing) > 0)
  stop("qc_manifest is missing column(s): ", paste(missing, collapse = ", "),
       "\n  Columns present: ", paste(names(qc), collapse = ", "))
if (!is.matrix(X_rel)) stop("X_rel must be a matrix with samples as rows.")

meta_all <- qc %>%
  filter(!no_data, sample %in% rownames(X_rel)) %>%
  mutate(EnvironmentCombined = factor(EnvironmentCombined,
                                      levels = c("Marine", "Transient", "Freshwater")),
         Site_clean = factor(Site_clean))

cat("  qc_manifest :", nrow(qc), "rows;", sum(qc$no_data), "with no data\n")
cat("  X_rel       :", nrow(X_rel), "samples x", ncol(X_rel), "genera\n")
cat("  usable      :", nrow(meta_all), "samples present in both\n\n")
cat("  reads_after_host range:",
    paste(format(range(meta_all$reads_after_host, na.rm = TRUE), big.mark = ","),
          collapse = " - "), "\n")
cat("  samples per threshold:\n")
for (thr in sensitivity_thresholds)
  cat(sprintf("    >= %7s : %2d samples\n", format(thr, big.mark = ","),
              sum(meta_all$reads_after_host >= thr, na.rm = TRUE)))

n_at_pub <- sum(meta_all$reads_after_host >= published_threshold, na.rm = TRUE)
if (n_at_pub != 37)
  cat(sprintf("\n  NOTE: a %s cut on reads_after_host keeps %d samples, not 37.\n",
              format(published_threshold, big.mark = ","), n_at_pub))

# =============================================================================
# 1b. WHICH SAMPLES THE PUBLISHED CUT ACTUALLY EXCLUDED
# =============================================================================
hdr("1b. WHAT THE PUBLISHED CUT EXCLUDED")

tp_path <- file.path(repo_dir_tables, "taxpasta_with_lineage.keep0.tsv")
if (file.exists(tp_path)) {
  tp <- read_tsv(tp_path, show_col_types = FALSE)
  tax_cols <- c("taxonomy_id", "name", "rank", "domain", "phylum",
                "class", "order", "family", "genus", "species")
  scols <- setdiff(names(tp), tax_cols)
  prok  <- tp %>% filter(domain %in% c("Bacteria", "Archaea"))
  prok_reads <- tibble(col = scols,
                       r = sapply(scols, function(s) sum(prok[[s]], na.rm = TRUE))) %>%
    mutate(sample = str_extract(col, "^SRR[0-9]+")) %>%
    group_by(sample) %>% summarise(prok_reads = sum(r), .groups = "drop") %>%
    arrange(prok_reads)

  kept <- rownames(X_rel)
  excluded <- prok_reads %>% filter(!sample %in% kept)
  cat("  taxpasta samples:", nrow(prok_reads), " | retained in X_rel:", length(kept), "\n")
  cat("  EXCLUDED:\n"); print(as.data.frame(excluded))
  cat("  lowest retained:\n")
  print(as.data.frame(prok_reads %>% filter(sample %in% kept) %>% head(2)))

  gap_lo <- max(excluded$prok_reads)
  gap_hi <- min(prok_reads$prok_reads[prok_reads$sample %in% kept])
  cat(sprintf("\n  Any threshold in (%s , %s] gives the same 37 libraries - a %.1f-fold\n",
              format(gap_lo, big.mark = ","), format(gap_hi, big.mark = ","),
              gap_hi / gap_lo))
  cat("  gap, so the exact cut-off is immaterial. That is the answer to R1 #20.\n")
  if (published_threshold < gap_lo)
    cat(sprintf("  CAVEAT: a strict %s cut would NOT have excluded %s (%s reads).\n",
                format(published_threshold, big.mark = ","),
                excluded$sample[which.max(excluded$prok_reads)],
                format(gap_lo, big.mark = ",")))
  write_tsv(prok_reads %>% mutate(retained = sample %in% kept),
            file.path(out_tab, "DIAG_q20_prokaryotic_reads_per_sample_as_used.tsv"))
} else {
  cat("  taxpasta table not found at", tp_path, "- section skipped\n")
}

# =============================================================================
# 2. THE SENSITIVITY ANALYSIS, BOTH VARIANTS
# =============================================================================
hdr("2. READ-THRESHOLD SENSITIVITY")

run_thr <- function(thr, blocked) {
  keep <- meta_all %>% filter(reads_after_host >= thr) %>% pull(sample)
  if (length(keep) < min_keep) return(NULL)                       # 00:496
  m <- meta_all %>% filter(sample %in% keep)
  Xs <- X_rel[m$sample, , drop = FALSE]
  D  <- vegdist(Xs, method = "bray")                              # 00:498
  set.seed(cap_seed)                                              # 00:501
  cap <- capscale(D ~ EnvironmentCombined + depth_mid_cm + Condition(Site_clean),
                  data = m, sqrt.dist = TRUE)                     # 00:502
  perms <- if (blocked) how(nperm = n_perm,
                            blocks = droplevels(m$Site_clean))    # 099:581
           else n_perm
  a <- anova(cap, by = "terms", permutations = perms)             # 00:503
  tibble(
    variant   = if (blocked) "2: site-blocked (099)" else "1: plain (00_qc)",
    threshold = thr,
    n         = nrow(m),
    n_genera  = ncol(Xs),
    Env_R2    = a["EnvironmentCombined", "SumOfSqs"] / cap$tot.chi,
    Env_F     = a["EnvironmentCombined", "F"],
    Env_p     = a["EnvironmentCombined", "Pr(>F)"],
    Depth_R2  = a["depth_mid_cm", "SumOfSqs"] / cap$tot.chi,
    Depth_F   = a["depth_mid_cm", "F"],
    Depth_p   = a["depth_mid_cm", "Pr(>F)"])
}

sens <- bind_rows(
  map_dfr(sensitivity_thresholds, run_thr, blocked = FALSE),
  map_dfr(sensitivity_thresholds, run_thr, blocked = TRUE))

cat("-- inertia fractions by read threshold, the published metric --\n")
print(as.data.frame(sens %>%
  mutate(Env_pct = 100 * Env_R2, Depth_pct = 100 * Depth_R2) %>%
  select(variant, threshold, n, Env_pct, Env_p, Depth_pct, Depth_p)), digits = 4)

ref <- sens %>% filter(threshold == published_threshold)
cat("\n-- change relative to the published", published_threshold, "cut --\n")
print(as.data.frame(sens %>%
  left_join(ref %>% select(variant, ref_env = Env_R2, ref_dep = Depth_R2),
            by = "variant") %>%
  mutate(d_env_pct   = 100 * (Env_R2   - ref_env),
         d_depth_pct = 100 * (Depth_R2 - ref_dep)) %>%
  select(variant, threshold, n, d_env_pct, d_depth_pct)), digits = 3)

all_sig <- all(sens$Env_p < 0.05 & sens$Depth_p < 0.05, na.rm = TRUE)

# =============================================================================
# 3. FIGURE
# =============================================================================
hdr("3. FIGURE")

pA <- sens %>%
  select(variant, threshold, n, Env_R2, Depth_R2) %>%
  pivot_longer(c(Env_R2, Depth_R2), names_to = "term", values_to = "r2") %>%
  mutate(term = recode(term, Env_R2 = "Environment | core",
                             Depth_R2 = "Depth | core")) %>%
  ggplot(aes(factor(threshold), 100 * r2, colour = term, group = term)) +
  geom_vline(xintercept = which(sensitivity_thresholds == published_threshold),
             linetype = 2, colour = "grey55", linewidth = 0.4) +
  geom_line(linewidth = 0.5) +
  geom_point(size = 2.4) +
  geom_text(aes(label = paste0("n=", n)), vjust = -1.1, size = 2.7,
            show.legend = FALSE) +
  facet_wrap(~ variant) +
  scale_colour_manual(values = c(`Environment | core` = "#2C6E8F",
                                 `Depth | core` = "#DFAC5A")) +
  labs(x = "Minimum fastp-surviving reads (nested stricter subsets)",
       y = "Constrained inertia as % of total", colour = NULL,
       title = "R1 #20: does the read threshold change the conclusion?",
       subtitle = "dashed line = the 50,000-read cut used in the manuscript") +
  theme_q20
ggsave(file.path(out_fig, "pQ20_read_threshold_sensitivity.svg"), pA, width = 8, height = 4.5)
ggsave(file.path(out_fig, "pQ20_read_threshold_sensitivity.png"), pA, width = 8, height = 4.5, dpi = 300)
cat("    wrote: pQ20_read_threshold_sensitivity.{svg,png}\n")

# =============================================================================
# 4. RECORDS
# =============================================================================
hdr("4. WRITE")

write_tsv(sens, file.path(out_tab, "DIAG_q20_read_threshold_sensitivity_as_used.tsv"))
write_tsv(meta_all %>% select(all_of(need)) %>% arrange(reads_after_host),
          file.path(out_tab, "DIAG_q20_reads_per_sample_as_used.tsv"))

cat("  2 tables ->", out_tab, "\n")
cat("  1 figure ->", out_fig, "\n")
cat("\n=== 08_revision_q20_read_threshold.R complete ===\n")
