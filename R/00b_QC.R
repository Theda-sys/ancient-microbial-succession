# =============================================================================
# 00b_QC — Library clonality (fastp duplication rate)   [v2 — syntax fixes]
# Norway sedaDNA project
#
# CHANGES FROM v1
#   - qc_dup coerced to tibble immediately after the join. qc_reviewer descends
#     from read.csv and is a data.frame; print(n = Inf) on a data.frame
#     partial-matches n -> na.print in print.default and errors.
#   - Falco diagnostic message: comma-separated strings inside a {} block are
#     a syntax error. Built with paste0() and cat()'d as one string.
#   - safe_rho() guards the section-10 sprintf against zero-length subscripts
#     if a site drops out of dup_partial.
#
# PURPOSE
#   Reads were NOT deduplicated (taxprofiler shortread_qc_dedup = false, flag
#   not passed). Establish whether that threatens (a) the ecology and (b) the
#   damage analyses. Separate questions, separate failure modes, separate
#   verdicts.
#
# REQUIRES (from 00_qc_depth_correlation.R, run first):
#   gen, qc_reviewer, get_sample(), cols_env, theme_qc, env_order, site_order,
#   base_dir, snap_dir, out_fig
#
# NOTE ON TOOL CHOICE
#   fastp-pct_duplication is the ONLY valid column here.
#   fastqc_falco-*percent_duplicates measures something else:
#     - first ~100k reads only (subsample)
#     - first 50 bp of each read only
#     - R1 and R2 scored separately
#   On short aDNA fragments with adapter read-through, adapter sequence falls
#   INSIDE falco's 50 bp window and is identical across reads by construction,
#   so falco calls it duplication. Not a conservative bound. Never substitute.
# =============================================================================

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(readr)
  library(tibble); library(stringr); library(ggplot2)
})

# =============================================================================
# 0. Preconditions
# =============================================================================
for (obj in c("gen", "qc_reviewer", "get_sample", "cols_env",
              "theme_qc", "env_order", "site_order", "base_dir",
              "snap_dir", "out_fig")) {
  if (!exists(obj)) stop("Missing object '", obj,
                         "'. Run 00_qc_depth_correlation.R first.")
}

# out_tab is reassigned downstream in the parent script (currently ends up as
# .../tabels/stat_fragility). Rebuild and pin locally.
out_tab_dup <- file.path(base_dir, "manuscript_final", "tabels")
if (!dir.exists(out_tab_dup))
  stop("Table directory does not exist: ", out_tab_dup)
cat("Tables will be written to:", out_tab_dup, "\n")

# =============================================================================
# 1. Column selection — EXPLICIT, never positional
# =============================================================================
dup_candidates <- grep("dup", names(gen), value = TRUE, ignore.case = TRUE)
cat("\n=== Candidate duplication columns in general_stats ===\n")
print(dup_candidates)

dup_name <- grep("^fastp-pct_duplication$", dup_candidates, value = TRUE)
if (length(dup_name) != 1) {
  stop("Expected exactly one 'fastp-pct_duplication' column; found ",
       length(dup_name), ".\n",
       "Do NOT substitute a falco column — see header note.\n",
       "If fastp-pct_duplication is genuinely absent, parse duplication.rate ",
       "from the fastp JSONs on the cluster instead.")
}
cat("\n>> USING:   ", dup_name, "\n")
cat(">> REJECTED:", paste(setdiff(dup_candidates, dup_name), collapse = ", "), "\n")

# =============================================================================
# 2. Extraction — conflicts are a hard error
# =============================================================================
dup_raw <- gen %>%
  mutate(sample = get_sample(Sample)) %>%
  filter(!is.na(sample)) %>%
  select(sample, dup_pct = all_of(dup_name)) %>%
  mutate(dup_pct = as.numeric(dup_pct)) %>%
  filter(!is.na(dup_pct))

dup_conflict <- dup_raw %>%
  group_by(sample) %>%
  summarise(n_rows = n(), n_uniq = n_distinct(round(dup_pct, 6)),
            .groups = "drop") %>%
  filter(n_uniq > 1) %>%
  as_tibble()

if (nrow(dup_conflict) > 0) {
  print(dup_conflict, n = Inf)
  stop("Samples above have >1 DISTINCT fastp duplication value.\n",
       "fastp emits one value per sample. Multiple distinct values means ",
       "get_sample() is collapsing rows that should stay separate ",
       "(e.g. lane- or run-level entries). Inspect gen$Sample. DO NOT average.")
}

dup_df <- dup_raw %>% distinct(sample, .keep_all = TRUE)
cat("\nfastp rows recovered:", nrow(dup_df), "\n")

# =============================================================================
# 3. Scale normalisation and join
# =============================================================================
# MultiQC general_stats reports a percentage; fastp JSON reports a fraction.
if (max(dup_df$dup_pct, na.rm = TRUE) <= 1) {
  message("Values <= 1 throughout: treating as fractions, converting to %.")
  dup_df <- dup_df %>% mutate(dup_pct = dup_pct * 100)
}
stopifnot(all(dup_df$dup_pct >= 0 & dup_df$dup_pct <= 100))

# as_tibble() here is load-bearing: qc_reviewer is a data.frame and
# print(x, n = Inf) on a data.frame errors via na.print partial matching.
qc_dup <- qc_reviewer %>%
  left_join(dup_df, by = "sample") %>%
  filter(!is.na(dup_pct)) %>%
  as_tibble()

# ---- Sample accounting — name the missing, don't just count them ----
missing_dup <- setdiff(qc_reviewer$sample, dup_df$sample)
cat("\n=== SAMPLE ACCOUNTING ===\n")
cat("Rows in qc_reviewer :", nrow(qc_reviewer), "\n")
cat("With fastp dup data :", nrow(qc_dup), "\n")
cat("Missing             :", length(missing_dup), "\n")
if (length(missing_dup) > 0) {
  cat("Missing samples:\n")
  missing_tbl <- qc_reviewer %>%
    filter(sample %in% missing_dup) %>%
    select(sample, Site_clean, EnvironmentCombined,
           depth_mid_cm, reads_after_hostremoval) %>%
    as_tibble()
  print(missing_tbl, n = Inf)
  cat(">> These must be explained in the Methods exclusion paragraph.\n")
} else {
  missing_tbl <- NULL
}

# =============================================================================
# 4. Diagnostic — fastp vs falco (diagnostic only, not a test)
# =============================================================================
falco_name <- grep("falco.*pre_trimming.*percent_duplicates",
                   names(gen), value = TRUE)

if (length(falco_name) == 1) {
  falco_df <- gen %>%
    mutate(sample = get_sample(Sample)) %>%
    filter(!is.na(sample)) %>%
    select(sample, falco_pct = all_of(falco_name)) %>%
    mutate(falco_pct = as.numeric(falco_pct)) %>%
    filter(!is.na(falco_pct)) %>%
    group_by(sample) %>%
    summarise(falco_pct = mean(falco_pct), .groups = "drop")  # R1/R2 mean: diagnostic only
  
  dup_compare <- qc_dup %>%
    select(sample, Site_clean, dup_pct, mean_read_length) %>%
    inner_join(falco_df, by = "sample") %>%
    mutate(inflation = falco_pct - dup_pct)
  
  cat("\n=== DIAGNOSTIC: fastp vs falco ===\n")
  cat(sprintf("fastp  median = %.2f%%\n", median(dup_compare$dup_pct)))
  cat(sprintf("falco  median = %.2f%%\n", median(dup_compare$falco_pct)))
  cat(sprintf("falco inflation over fastp: median %.2f pp (range %.2f to %.2f)\n",
              median(dup_compare$inflation),
              min(dup_compare$inflation), max(dup_compare$inflation)))
  
  infl_len <- cor.test(dup_compare$inflation, dup_compare$mean_read_length,
                       method = "spearman", exact = FALSE)
  cat(sprintf("inflation ~ mean_read_length: rho = %.3f, p = %.4g\n",
              infl_len$estimate, infl_len$p.value))
  
  infl_msg <- if (infl_len$estimate < 0 && infl_len$p.value < 0.05) {
    paste0(">> Inflation is strongest in the SHORTEST libraries: consistent\n",
           "   with adapter read-through inside falco's 50bp window. Confirms\n",
           "   falco is unusable here and supports the no-FASTQ-dedup rationale.\n")
  } else {
    paste0(">> Inflation not length-dependent. Falco is still the wrong metric,\n",
           "   but the adapter-read-through explanation is not supported.\n")
  }
  cat(infl_msg)
  
} else {
  falco_df <- NULL; dup_compare <- NULL; infl_len <- NULL
  message("Falco column not found (or ambiguous); skipping comparison diagnostic.")
}

# =============================================================================
# 5. Descriptives — these fill [X], [Y], [Z] in the Methods
# =============================================================================
cat("\n=== DUPLICATION RATE: DESCRIPTIVES ===\n")
cat(sprintf("n = %d | median = %.2f%% | range = %.2f-%.2f%% | IQR = %.2f-%.2f%%\n",
            nrow(qc_dup), median(qc_dup$dup_pct),
            min(qc_dup$dup_pct), max(qc_dup$dup_pct),
            quantile(qc_dup$dup_pct, .25), quantile(qc_dup$dup_pct, .75)))

dup_by_site <- qc_dup %>%
  group_by(Site_clean) %>%
  summarise(n = n(), median = median(dup_pct), q25 = quantile(dup_pct, .25),
            q75 = quantile(dup_pct, .75), min = min(dup_pct),
            max = max(dup_pct), .groups = "drop")

dup_by_env <- qc_dup %>%
  group_by(EnvironmentCombined) %>%
  summarise(n = n(), median = median(dup_pct), q25 = quantile(dup_pct, .25),
            q75 = quantile(dup_pct, .75), min = min(dup_pct),
            max = max(dup_pct), .groups = "drop")

cat("\n-- by site --\n");        print(dup_by_site)
cat("\n-- by environment --\n"); print(dup_by_env)

# =============================================================================
# 6. TESTS
#    depth and Age_kyrBP_est are the same stratigraphic axis. Only depth is
#    tested; testing both would double-count the same evidence.
# =============================================================================

# ---- TEST 1: dup ~ depth, within site --------------------------------------
dup_depth_test <- qc_dup %>%
  filter(!is.na(depth_mid_cm)) %>%
  group_by(Site_clean) %>%
  summarise(
    n       = n(),
    rho     = cor(dup_pct, depth_mid_cm, method = "spearman"),
    p_value = cor.test(dup_pct, depth_mid_cm, method = "spearman",
                       exact = FALSE)$p.value,
    .groups = "drop"
  ) %>%
  mutate(p_adj = p.adjust(p_value, method = "BH"),
         significant = p_adj < 0.05)

cat("\n=== TEST 1: dup ~ depth (within-site Spearman, BH) ===\n")
print(dup_depth_test)
cat(paste0(">> Read together with TEST 4. Fragmentation tracks depth, so a raw\n",
           "   dup~depth correlation is EXPECTED from the length artifact\n",
           "   alone. TEST 5 is the honest test.\n"))

# ---- TEST 1b: dup ~ depth, within site, TRANSIENT ONLY ----------------------
#    Marine and Freshwater sit at the ends of the depth range, so full-site
#    correlations partly re-express the environment contrast. Transient-only
#    is the clean within-phase test of a depth effect.
dup_depth_trans <- qc_dup %>%
  filter(!is.na(depth_mid_cm), EnvironmentCombined == "Transient") %>%
  group_by(Site_clean) %>%
  filter(n() >= 5) %>%
  summarise(
    n       = n(),
    rho     = cor(dup_pct, depth_mid_cm, method = "spearman"),
    p_value = cor.test(dup_pct, depth_mid_cm, method = "spearman",
                       exact = FALSE)$p.value,
    .groups = "drop"
  ) %>%
  mutate(p_adj = p.adjust(p_value, method = "BH"),
         significant = p_adj < 0.05)

cat("\n=== TEST 1b: dup ~ depth, TRANSIENT ONLY (within-site Spearman, BH) ===\n")
print(dup_depth_trans)

# ---- TEST 2: dup ~ environment (unblocked) ---------------------------------
dup_env_kw <- kruskal.test(dup_pct ~ EnvironmentCombined, data = qc_dup)
cat("\n=== TEST 2: dup ~ environment (Kruskal-Wallis, UNBLOCKED) ===\n")
cat(sprintf("chi-sq = %.3f, df = %d, p = %.4g\n",
            dup_env_kw$statistic, dup_env_kw$parameter, dup_env_kw$p.value))
cat(sprintf(paste0(">> CAUTION: Marine n = %d. Underpowered, and environment is\n",
                   "   confounded with site. TEST 2b is the blocked version\n",
                   "   and is what the verdict uses.\n"),
            sum(qc_dup$EnvironmentCombined == "Marine")))

# ---- TEST 2b: dup ~ environment, blocked on site ---------------------------
#    Rank-transform then sequential ANOVA with Site FIRST, matching the
#    Site + term convention used in the PERMANOVA analyses.
dup_env_blocked <- anova(
  lm(rank(dup_pct) ~ Site_clean + EnvironmentCombined, data = qc_dup)
)
cat("\n=== TEST 2b: rank(dup) ~ Site + Environment (sequential ANOVA) ===\n")
print(dup_env_blocked)

# ---- TEST 3: dup ~ library size --------------------------------------------
dup_size_test <- cor.test(qc_dup$dup_pct, qc_dup$reads_after_hostremoval,
                          method = "spearman", exact = FALSE)
cat("\n=== TEST 3: dup ~ library size (pooled Spearman) ===\n")
cat(sprintf("n = %d, rho = %.3f, p = %.4g\n", nrow(qc_dup),
            dup_size_test$estimate, dup_size_test$p.value))

# ---- TEST 4: dup ~ mean read length — the mechanistic test -----------------
dup_len_test <- cor.test(qc_dup$dup_pct, qc_dup$mean_read_length,
                         method = "spearman", exact = FALSE)
cat("\n=== TEST 4: dup ~ mean read length (pooled Spearman) ===\n")
cat(sprintf("n = %d, rho = %.3f, p = %.4g\n",
            sum(!is.na(qc_dup$mean_read_length)),
            dup_len_test$estimate, dup_len_test$p.value))

len_msg <- if (dup_len_test$estimate < 0 && dup_len_test$p.value < 0.05) {
  paste0(">> NEGATIVE + SIGNIFICANT: fastp duplicate calling is length-\n",
         "   artifacted in this dataset. This is a RESULT: it demonstrates\n",
         "   FASTQ-level sequence-identity dedup would have preferentially\n",
         "   removed authentic reads from the most degraded libraries.\n",
         "   Cite it in Methods.\n")
} else if (dup_len_test$estimate < 0) {
  paste0(">> Negative but n.s.: length artifact suggested, not demonstrable.\n",
         "   Justify no-dedup on level and structure, not on this.\n")
} else {
  paste0(">> Not negative: no length artifact in the fastp estimate. The\n",
         "   no-dedup justification must rest on TEST 5 and the descriptives.\n")
}
cat(len_msg)

# ---- TEST 5: partial Spearman, dup ~ depth | length + library size ---------
if (!requireNamespace("ppcor", quietly = TRUE))
  install.packages("ppcor", repos = "https://cloud.r-project.org")

dup_partial <- qc_dup %>%
  filter(!is.na(depth_mid_cm), !is.na(mean_read_length),
         !is.na(reads_after_hostremoval)) %>%
  group_by(Site_clean) %>%
  group_modify(~{
    if (nrow(.x) < 6)
      return(tibble(n = nrow(.x), rho_partial = NA_real_, p_value = NA_real_))
    pc <- ppcor::pcor.test(
      x = .x$dup_pct, y = .x$depth_mid_cm,
      z = as.data.frame(.x[, c("mean_read_length", "reads_after_hostremoval")]),
      method = "spearman"
    )
    tibble(n = nrow(.x), rho_partial = pc$estimate, p_value = pc$p.value)
  }) %>%
  ungroup() %>%
  mutate(p_adj = p.adjust(p_value, method = "BH"),
         significant = p_adj < 0.05)

cat("\n=== TEST 5: dup ~ depth | read_length + library size (within site) ===\n")
print(dup_partial)

# =============================================================================
# 7. VERDICTS — two questions, two answers
# =============================================================================
env_p_blocked <- dup_env_blocked["EnvironmentCombined", "Pr(>F)"]

structured <- any(dup_partial$significant,     na.rm = TRUE) ||
  any(dup_depth_trans$significant, na.rm = TRUE) ||
  (!is.na(env_p_blocked) && env_p_blocked < 0.05)
high <- median(qc_dup$dup_pct) > 20

cat("\n\n#############################################################\n")
cat("=== VERDICT 1: ECOLOGY (RPM, dbRDA, Mantel, PERMANOVA) ===\n")
cat(if (!structured) {
  "PASS. Clonality is neither depth- nor environment-structured. Uniform
inflation is divided out by RPM normalisation and cannot generate the
depth gradient. Report level and non-structure in Methods; proceed.
"
} else {
  "FAIL. Clonality is structured. Required: condition the dbRDA on dup_pct and
re-report the depth R2 as a sensitivity analysis. If depth survives, one
Results sentence plus a supplementary table. If it does not, the depth
gradient cannot be claimed as ecological.
"
})

cat("\n=== VERDICT 2: DAMAGE (CtoT-0, PyDamage, MAG authentication) ===\n")
cat(if (!high) {
  "PASS. Clonality low enough that terminal C->T pseudoreplication is minor.
State the rate in Methods and proceed.
"
} else {
  "FAIL. Coordinate-based duplicate removal (samtools markdup, both fragment
ends, on merged reads) is required on the compmap_v3 BAMs before CtoT-0 and
the RPM denominators are defensible. This does NOT require re-running
taxprofiler or the assembly.
"
})
cat("#############################################################\n")

cat(paste0("\n>> These verdicts are independent. Clonality can be too high for\n",
           "   the damage analysis while being harmless to the ecology: RPM\n",
           "   absorbs uniform inflation, a C->T frequency does not.\n"))

# =============================================================================
# 8. Panel F — duplication vs depth
#    ISME convention: no inferential statistics in the panel or caption.
# =============================================================================
pQC_F <- ggplot(
  qc_dup %>% filter(!is.na(depth_mid_cm)),
  aes(x = depth_mid_cm, y = dup_pct, colour = EnvironmentCombined)
) +
  geom_point(size = 2.5, alpha = 0.8) +
  facet_wrap(~ Site_clean, scales = "free_x", nrow = 1) +
  scale_colour_manual(values = cols_env, name = NULL) +
  labs(
    tag = "F",
    x   = "Sediment depth (cm)",
    y   = "Duplication rate (%)",
    caption = paste0(
      "fastp sequence-identity duplication estimate on raw reads. ",
      "Reads were not deduplicated; see Methods."
    )
  ) +
  theme_qc +
  theme(legend.position = "none",
        plot.caption = element_text(size = 7.5, colour = "grey40", hjust = 0))

ggsave(file.path(out_fig, "QC_panel_F_duplication.svg"), pQC_F,
       width = 8, height = 2.6)
ggsave(file.path(out_fig, "QC_panel_F_duplication.png"), pQC_F,
       width = 8, height = 2.6, dpi = 300)
message("Saved: QC_panel_F_duplication")

# =============================================================================
# 9. Persist — with a path guard so S1 does not land in stat_fragility/
# =============================================================================
dup_stats <- list(
  created            = Sys.time(),
  column_used        = dup_name,
  columns_rejected   = setdiff(dup_candidates, dup_name),
  dup_df             = dup_df,
  qc_dup             = qc_dup,
  missing_samples    = missing_dup,
  by_site            = dup_by_site,
  by_env             = dup_by_env,
  dup_compare        = dup_compare,
  falco_inflation    = infl_len,
  test1_depth        = dup_depth_test,
  test1b_transient   = dup_depth_trans,
  test2_env_kw       = dup_env_kw,
  test2b_env_blocked = dup_env_blocked,
  test3_size         = dup_size_test,
  test4_length       = dup_len_test,
  test5_partial      = dup_partial,
  verdict_ecology    = !structured,
  verdict_damage     = !high
)
saveRDS(dup_stats, file.path(snap_dir, "duplication_stats.rds"))

s1_path <- file.path(out_tab_dup, "Supplementary_Table_S1_duplication.csv")
write_csv(
  qc_dup %>%
    select(sample, Site_clean, EnvironmentCombined, depth_mid_cm,
           Age_kyrBP_est, dup_pct, mean_read_length,
           reads_after_hostremoval, reads_mapped_percent, frac_classified) %>%
    arrange(Site_clean, depth_mid_cm),
  s1_path
)
stopifnot(file.exists(s1_path))
cat("\nWrote:", s1_path, "\n")

# =============================================================================
# 10. Methods numbers — paste-ready
# =============================================================================
safe_rho <- function(tbl, site) {
  v <- tbl$rho_partial[tbl$Site_clean == site]
  if (length(v) != 1) NA_real_ else v
}

cat("\n\n=== METHODS NUMBERS (paste-ready) ===\n\n")
cat(sprintf(
  "fastp-estimated duplication rates were %s across libraries (median %.1f%%,
range %.1f-%.1f%%; Table S1). Duplication was not related to sediment depth
within any core (partial Spearman controlling for mean fragment length and
library size: J1 rho = %.3f, J3 rho = %.3f, J4 rho = %.3f; all P_adj %s 0.05)
nor to palaeoenvironment after blocking on site (sequential ANOVA on ranks,
F = %.2f, P = %.3f).\n\n",
  ifelse(high, "moderate", "low"),
  median(qc_dup$dup_pct), min(qc_dup$dup_pct), max(qc_dup$dup_pct),
  safe_rho(dup_partial, "J1"),
  safe_rho(dup_partial, "J3"),
  safe_rho(dup_partial, "J4"),
  ifelse(any(dup_partial$significant, na.rm = TRUE), "<", ">"),
  dup_env_blocked["EnvironmentCombined", "F value"],
  env_p_blocked
))

if (dup_len_test$estimate < 0 && dup_len_test$p.value < 0.05) {
  cat(sprintf(
    "ADDITIONAL SENTENCE (TEST 4 significant — use it):
Duplication estimates were inversely related to mean fragment length
(Spearman rho = %.3f, P = %.3g; n = %d), confirming that sequence-identity
duplicate calling is confounded with fragmentation in this dataset and would
have preferentially removed reads from the most degraded libraries.\n\n",
    dup_len_test$estimate, dup_len_test$p.value, nrow(qc_dup)))
}

cat("Checks still outstanding:\n")
cat("  - table(qc$library_udg_status) on Supplementary_Table_S1.tsv\n")
cat("  - samtools markdup status of compmap_v3 BAMs\n")
cat("  - nf-core/mag version from pipeline_info/software_versions.yml\n")
cat("  - reconcile sample n: 42 (stated) vs 43 (qc_reviewer) vs",
    nrow(qc_dup), "(with dup data)\n")

# One column into S2. Nothing else.
s2  <- read.csv("~/Documents/UiO/Stickelbacks/manuscript_final/tabels/supp_t2.csv")
s2  <- s2 %>%
  left_join(dup_df, by = "sample") %>%
  relocate(dup_pct, .after = mean_read_length)
stopifnot(nrow(s2) == 43, sum(!is.na(s2$dup_pct)) == 40)
write_tsv(s2, file.path(base_dir, "manuscript_final", "tabels",
                        "Supplementary_Table_S2.tsv"))
