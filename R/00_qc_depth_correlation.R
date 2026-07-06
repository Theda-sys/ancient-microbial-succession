# =============================================================================
# 00_QC — Screening QC figure and manifest
# Norway sedaDNA project

# Inputs:
#   meta_clean.csv
#   multiqc_general_stats.txt
#   multiqc_samtools_stats.txt
#   multiqc_kraken.txt
# =============================================================================
suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(stringr)
  library(readr)
  library(ggplot2)
  library(scales)
  library(patchwork)
  library(vegan)
})

# =============================================================================
# 0. Paths
# =============================================================================
base_dir <- normalizePath("~/Documents/UiO/Stickelbacks", mustWork = TRUE)
out_fig  <- "/Users/tubartol/Documents/UiO/Stickelbacks/manuscript_final/figures" 
out_tab  <- "/Users/tubartol/Documents/UiO/Stickelbacks/manuscript_final/tabels"
out_rds_df  <- "/Users/tubartol/Documents/UiO/Stickelbacks/manuscript_final/dataframes"
snap_dir <- "/Users/tubartol/Documents/UiO/Stickelbacks/manuscript_final/snapshots"
my_dir <- "/Users/tubartol/Documents/UiO/Stickelbacks/manuscript_final/my_tabels"

f_meta <- file.path(my_dir,    "meta_clean.csv")
f_gen  <- file.path(my_dir, "multiqc_general_stats.txt")
f_sam  <- file.path(my_dir, "multiqc_samtools_stats.txt")
f_krak <- file.path(my_dir, "multiqc_kraken.txt")

# =============================================================================
# 1. Shared aesthetics
# =============================================================================
env_order  <- c("Marine", "Transient", "Freshwater")
site_order <- c("J1", "J3", "J4")
cols_env   <- c(Marine = "#CD5C5C", Transient = "#71797E", Freshwater = "#4682B4")

theme_qc <- theme_bw(base_size = 11) +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.border     = element_rect(colour = "grey70", linewidth = 0.4),
    strip.background = element_rect(fill = "grey95", colour = "grey70"),
    strip.text       = element_text(size = 10),
    axis.text.x      = element_text(angle = 45, hjust = 1, size = 12,
                                    colour = "grey30"),
    axis.text.y      = element_text(size = 12),
    axis.title       = element_text(size = 12),
    legend.position  = "top",
    legend.text      = element_text(size = 10),
    legend.key.size  = unit(0.4, "cm")
  )

# Helper: extract SRR/ERR/DRR accession from any string
get_sample <- function(x) str_extract(x, "(SRR|ERR|DRR)\\d+")

# Helper: extract integer from JSON-like MultiQC string {'key': 12345}
extract_count <- function(x) as.numeric(str_extract(x, "\\d+"))

# Helper: save panel as both svg and png
save_panel <- function(plot, name, w, h) {
  ggsave(file.path(out_fig, paste0(name, ".svg")),
         plot, width = w, height = h)
  ggsave(file.path(out_fig, paste0(name, ".png")),
         plot, width = w, height = h, dpi = 300)
  message("Saved: ", name)
}

# =============================================================================
# 2. Load metadata
# =============================================================================
meta_clean <- read.csv(f_meta, stringsAsFactors = FALSE) %>%
  mutate(sample = as.character(sample))

stopifnot(all(c("sample", "EnvironmentCombined", "Site_clean",
                "depth_mid_cm") %in% names(meta_clean)))

meta_clean <- meta_clean %>%
  filter(EnvironmentCombined %in% env_order,
         Site_clean %in% site_order) %>%
  mutate(
    EnvironmentCombined = factor(EnvironmentCombined, levels = env_order),
    Site_clean          = factor(Site_clean,          levels = site_order)
  )

cat("=== Metadata ===\n")
cat("Samples:", nrow(meta_clean), "\n")
meta_clean %>% count(EnvironmentCombined) %>% print()
meta_clean %>% count(Site_clean)          %>% print()

# =============================================================================
# 3. Load and parse MultiQC tables
# =============================================================================
gen  <- read_tsv(f_gen,  show_col_types = FALSE)
sam  <- read_tsv(f_sam,  show_col_types = FALSE)
krak <- read_tsv(f_krak, show_col_types = FALSE)

# ---- 3a. fastp: reads after host removal ----
reads_df <- gen %>%
  mutate(sample = get_sample(Sample)) %>%
  filter(!is.na(sample)) %>%
  select(
    sample,
    reads_after_hostremoval = `fastp-filtering_result_passed_filter_reads`,
    pct_mapped_bowtie2      = `bowtie2-overall_alignment_rate`
  ) %>%
  mutate(across(-sample, as.numeric)) %>%
  distinct(sample, .keep_all = TRUE)

cat("\nreads_df rows:", nrow(reads_df), "\n")
cat("reads_after_hostremoval range:",
    round(range(reads_df$reads_after_hostremoval, na.rm = TRUE)), "\n")

# ---- 3b. Samtools: mapped counts + mean read length ----
mapped_df <- sam %>%
  mutate(sample = get_sample(Sample)) %>%
  filter(!is.na(sample)) %>%
  select(
    sample,
    raw_total_sequences,
    reads_mapped,
    reads_unmapped,
    reads_mapped_percent,
    mean_read_length = average_length
  ) %>%
  mutate(across(-sample, as.numeric)) %>%
  distinct(sample, .keep_all = TRUE)

cat("mapped_df rows:", nrow(mapped_df), "\n")

# ---- 3c. Kraken: classified/unclassified ----
# NOTE: R and U columns are JSON strings: {'root': 7194716}
# extract_count() pulls the integer with regex
kraken_raw <- krak %>%
  mutate(sample = get_sample(Sample)) %>%
  filter(!is.na(sample)) %>%
  group_by(sample) %>%
  slice(1) %>%                    # one row per sample
  ungroup() %>%
  select(sample, classified = R, unclassified = U) %>%
  mutate(
    classified   = extract_count(classified),
    unclassified = extract_count(unclassified),
    total_krak   = classified + unclassified
  ) %>%
  filter(!is.na(classified), !is.na(unclassified), total_krak > 0) %>%
  mutate(
    frac_classified   = classified   / total_krak,
    frac_unclassified = unclassified / total_krak
  ) %>%
  select(sample, frac_classified, frac_unclassified)

cat("kraken_raw rows:", nrow(kraken_raw), "\n")
cat("frac_classified range:",
    round(range(kraken_raw$frac_classified), 3), "\n")
cat("Kraken matches in meta_clean:",
    sum(kraken_raw$sample %in% meta_clean$sample), "\n")

# =============================================================================
# 4. Build master QC table
# =============================================================================
qc_reviewer <- meta_clean %>%
  select(sample, Site_clean, EnvironmentCombined,
         depth_mid_cm, Age_kyrBP_est) %>%
  left_join(reads_df,   by = "sample") %>%
  left_join(mapped_df,  by = "sample") %>%
  left_join(kraken_raw, by = "sample")

cat("\n=== qc_reviewer ===\n")
cat("Rows:", nrow(qc_reviewer), "\n")
cat("NA reads_after_hostremoval:",
    sum(is.na(qc_reviewer$reads_after_hostremoval)), "\n")
cat("NA reads_mapped_percent:",
    sum(is.na(qc_reviewer$reads_mapped_percent)), "\n")
cat("NA mean_read_length:",
    sum(is.na(qc_reviewer$mean_read_length)), "\n")
cat("NA frac_classified:",
    sum(is.na(qc_reviewer$frac_classified)), "\n")

# Auto-detect read count units
reads_max   <- max(qc_reviewer$reads_after_hostremoval, na.rm = TRUE)
reads_scale <- ifelse(reads_max < 10000, 1000, 1)
cat("reads_scale:", reads_scale,
    "(max raw value:", reads_max, ")\n")

# =============================================================================
# 5. Depth ~ read correlation test (reviewer-required)
# =============================================================================
depth_read_test <- qc_reviewer %>%
  filter(!is.na(depth_mid_cm),
         !is.na(reads_after_hostremoval),
         reads_after_hostremoval > 0) %>%
  group_by(Site_clean) %>%
  summarise(
    n            = n(),
    rho          = cor(depth_mid_cm, reads_after_hostremoval,
                       method = "spearman", use = "complete.obs"),
    p_value      = cor.test(depth_mid_cm, reads_after_hostremoval,
                            method = "spearman", exact = FALSE)$p.value,
    age_range_yr = (max(Age_kyrBP_est, na.rm = TRUE) -
                      min(Age_kyrBP_est, na.rm = TRUE)) * 1000,
    .groups = "drop"
  ) %>%
  mutate(
    p_adj       = p.adjust(p_value, method = "BH"),
    significant = p_adj < 0.05,
    Site_clean  = factor(Site_clean, levels = site_order)
  )

host_depth_test <- qc_reviewer %>%
  filter(!is.na(depth_mid_cm), !is.na(reads_mapped_percent)) %>%
  group_by(Site_clean) %>%
  summarise(
    n       = n(),
    rho     = cor(depth_mid_cm, reads_mapped_percent,
                  method = "spearman", use = "complete.obs"),
    p_value = cor.test(depth_mid_cm, reads_mapped_percent,
                       method = "spearman", exact = FALSE)$p.value,
    .groups = "drop"
  ) %>%
  mutate(p_adj = p.adjust(p_value, method = "BH"))

cat("\n=== Reads ~ depth (within-site Spearman) ===\n")
print(depth_read_test)
cat("\n=== Host fraction ~ depth ===\n")
print(host_depth_test)

# =============================================================================
# 6. Sample order (within-site by depth — critical for x-axis)
# =============================================================================
sample_order <- qc_reviewer %>%
  arrange(Site_clean, depth_mid_cm) %>%
  pull(sample) %>%
  unique()

base_df <- qc_reviewer %>%
  mutate(sample = factor(sample, levels = sample_order))

# =============================================================================
# 7. Panel A — Reads after host removal (log10)
# =============================================================================
pQC_A <- ggplot(
  base_df %>% filter(!is.na(reads_after_hostremoval),
                     reads_after_hostremoval > 0),
  aes(x    = sample,
      y    = reads_after_hostremoval * reads_scale,
      fill = EnvironmentCombined)
) +
  geom_col(colour = NA, width = 0.85) +
  geom_hline(yintercept = 50000, linetype = "dashed",
             colour = "grey40", linewidth = 0.4) +
  annotate("text", x = Inf, y = 65000, hjust = 1.1,
           label = "50k threshold", size = 2.8, colour = "grey40") +
  facet_grid(. ~ Site_clean, scales = "free_x", space = "free_x") +
  scale_fill_manual(values = cols_env, drop = FALSE, name = NULL) +
  scale_y_log10(labels = comma) +
  labs(
    tag     = "A",
    x       = NULL,
    y       = "Reads after host removal (log10)",
    caption = paste0("Dashed line: 50,000-read threshold. ",
                     "Samples ordered within site by sediment depth.")
  ) +
  theme_qc +
  theme(plot.caption = element_text(size = 7.5, colour = "grey40",
                                    hjust = 0))

# =============================================================================
# 8. Panel B — Host-mapped fraction
# =============================================================================
pQC_B <- ggplot(
  base_df %>% filter(!is.na(reads_mapped_percent)),
  aes(x    = sample,
      y    = reads_mapped_percent / 100,
      fill = EnvironmentCombined)
) +
  geom_col(colour = NA, width = 0.85) +
  facet_grid(. ~ Site_clean, scales = "free_x", space = "free_x") +
  scale_fill_manual(values = cols_env, drop = FALSE, name = NULL) +
  scale_y_continuous(labels = percent) +
  labs(
    tag     = "B",
    x       = NULL,
    y       = "Host-mapped fraction",
    caption = paste0(
      "Fraction of post-QC reads mapping to combined ",
      "H. sapiens / G. aculeatus / PhiX reference."
    )
  ) +
  theme_qc +
  theme(legend.position  = "none",
        plot.caption     = element_text(size = 7.5, colour = "grey40",
                                        hjust = 0))

# =============================================================================
# 9. Panel C — Kraken2 classified fraction
# =============================================================================
stopifnot(sum(!is.na(base_df$frac_classified)) > 0)

kraken_long <- base_df %>%
  filter(!is.na(frac_classified)) %>%
  select(sample, Site_clean, EnvironmentCombined,
         Classified   = frac_classified,
         Unclassified = frac_unclassified) %>%
  pivot_longer(c(Classified, Unclassified),
               names_to = "status", values_to = "fraction") %>%
  mutate(status = factor(status, levels = c("Unclassified", "Classified")))

# Verify fractions sum to 1
kr_check <- kraken_long %>%
  group_by(sample) %>%
  summarise(s = round(sum(fraction), 6))
stopifnot(all(kr_check$s == 1))
cat("Kraken fraction row sums: OK\n")

# counts per core
core_counts <- kraken_long %>%
  distinct(sample, Site_clean) %>%
  count(Site_clean, name = "n_samples")

core_labeller <- function(x) {
  labs <- setNames(
    paste0(levels(core_counts$Site_clean),
           " (n=", core_counts$n_samples[match(levels(core_counts$Site_clean),
                                               core_counts$Site_clean)], ")"),
    levels(core_counts$Site_clean)
  )
  labs[x]
}

pQC_C <- ggplot(
  kraken_long,
  aes(x = sample, y = fraction)
) +
  geom_col(
    aes(fill = status, colour = EnvironmentCombined),
    width = 0.85,
    linewidth = 0.6
  ) +
  facet_grid(
    . ~ Site_clean,
    scales  = "free_x",
    space   = "free_x",
    labeller = labeller(Site_clean = core_labeller)
  ) +
  scale_fill_manual(
    values = c(Unclassified = "grey88", Classified = "#78C593"),
    name   = NULL
  ) +
  scale_colour_manual(
    values = c(
      Marine     = "#CD5C5C",
      Transient  = "#71797E",
      Freshwater = "#4682B4"
    ),
    name = "Environment"
  ) +
  scale_y_continuous(labels = percent, limits = c(0, 1)) +
  labs(
    tag     = "C",
    x       = NULL,
    y       = "Fraction of reads (Kraken2)",
    caption = paste0(
      "High unclassified fraction (median 91%) is expected for sedaDNA: ",
      "environmental communities have limited reference database coverage ",
      "and short damaged reads reduce k-mer matching efficiency."
    )
  ) +
  theme_qc +
  theme(
    plot.caption   = element_text(size = 7.5, colour = "grey40", hjust = 0),
    axis.text.x    = element_text(angle = 90, vjust = 0.5, hjust = 1, size = 6),
    panel.spacing  = unit(0.15, "lines"),
    legend.position = "right"
  )

# =============================================================================
# 10. Panel D — Mean read length vs depth
# =============================================================================
pQC_D <- ggplot(
  base_df %>% filter(!is.na(mean_read_length), !is.na(depth_mid_cm)),
  aes(x = depth_mid_cm, y = mean_read_length,
      colour = EnvironmentCombined)
) +
  geom_point(size = 2.5, alpha = 0.8) +
  facet_wrap(~ Site_clean, scales = "free_x", nrow = 1) +
  scale_colour_manual(values = cols_env, name = NULL) +
  labs(
    tag     = "D",
    x       = "Sediment depth (cm)",
    y       = "Mean read length (bp)",
    caption = paste0(
      "Post-adapter trimming mean read length (samtools stats). ",
      "Reflects both fragmentation and quality trimming. ",
      "Expected 40–80 bp for highly degraded sedimentary aDNA."
    )
  ) +
  theme_qc +
  theme(legend.position = "none",
        plot.caption    = element_text(size = 7.5, colour = "grey40",
                                       hjust = 0))

# =============================================================================
# 11. Panel E — Depth ~ reads correlation (within-site)
# =============================================================================
pQC_E <- qc_reviewer %>%
  filter(!is.na(depth_mid_cm),
         !is.na(reads_after_hostremoval),
         reads_after_hostremoval > 0) %>%
  mutate(
    reads_plot          = reads_after_hostremoval * reads_scale,
    Site_clean          = factor(Site_clean,          levels = site_order),
    EnvironmentCombined = factor(EnvironmentCombined, levels = env_order)
  ) %>%
  ggplot(aes(x      = depth_mid_cm,
             y      = reads_plot,
             colour = EnvironmentCombined)) +
  geom_point(size = 2.5, alpha = 0.8) +
  geom_smooth(method    = "lm", se = TRUE,
              colour    = "grey30",
              linewidth = 0.5,
              linetype  = "dashed") +
  geom_text(
    data = depth_read_test %>%
      mutate(
        label = paste0("\u03c1 = ", round(rho, 2),
                       "\np_BH = ",  round(p_adj, 2))
      ),
    aes(label = label),
    x = -Inf, y = Inf,
    hjust = -0.1, vjust = 1.3,
    size = 2.8, colour = "grey20",
    inherit.aes = FALSE
  ) +
  facet_wrap(~ Site_clean, scales = "free_x", nrow = 1) +
  scale_y_log10(labels = comma) +
  scale_colour_manual(values = cols_env, name = NULL) +
  labs(
    tag     = "E",
    x       = "Sediment depth (cm)",
    y       = "Reads after host removal (log10)",
    caption = paste0(
      "Within-site Spearman \u03c1 and BH-adjusted p shown per panel. ",
      "Dashed line: OLS trend (descriptive only). ",
      "No significant depth-read correlation detected at any site ",
      "(all p_BH > 0.05)."
    )
  ) +
  theme_qc +
  theme(legend.position = "none",
        plot.caption    = element_text(size = 7.5, colour = "grey40",
                                       hjust = 0))

# =============================================================================
# 12. Save individual panels
# =============================================================================
save_panel(pQC_A, "FigS_QC_A_reads",       w = 10, h = 4)
save_panel(pQC_B, "FigS_QC_B_hostmapped",  w = 10, h = 4)
save_panel(pQC_C, "FigS_QC_C_kraken",      w = 8, h = 5)
save_panel(pQC_D, "FigS_QC_D_readlength",  w = 10, h = 3.5)
save_panel(pQC_E, "FigS_QC_E_depthcorr",   w = 10, h = 3.5)

# =============================================================================
# 14. Manifest
# =============================================================================
# (a) Rename misleading variable to match reality
qc_manifest <- qc_reviewer %>%
  mutate(
    reads_after_host = reads_after_hostremoval * reads_scale,
    low_read         = !is.na(reads_after_host) & reads_after_host < 50000,
    no_data          = is.na(reads_after_hostremoval)
  ) %>%
  select(sample, Site_clean, EnvironmentCombined,
         depth_mid_cm, Age_kyrBP_est,
         reads_after_host, reads_mapped_percent,
         mean_read_length, frac_classified,
         low_read, no_data) %>%
  arrange(Site_clean, depth_mid_cm)

# (b) Extend sensitivity: multiple thresholds, not just 50k
sensitivity_thresholds <- c(10000, 20000, 50000, 100000)

sens_multi <- purrr::map_dfr(sensitivity_thresholds, function(thr) {
  keep <- qc_manifest %>%
    filter(!no_data, reads_after_host >= thr, sample %in% meta_mod$sample) %>%
    pull(sample)
  
  if (length(keep) < 10) return(NULL)
  
  meta_sub <- meta_mod %>% filter(sample %in% keep)
  D_sub    <- vegdist(X_rel[keep, , drop = FALSE], method = "bray")
  
  set.seed(1)
  cap_sub  <- capscale(D_sub ~ EnvironmentCombined + depth_mid_cm +
                         Condition(Site_clean),
                       data = meta_sub, sqrt.dist = TRUE)
  a_sub <- anova(cap_sub, by = "terms", permutations = 9999)
  
  tibble(
    threshold = thr,
    n         = length(keep),
    Env_R2    = round(a_sub["EnvironmentCombined","SumOfSqs"] / cap_sub$tot.chi, 3),
    Env_p     = a_sub["EnvironmentCombined","Pr(>F)"],
    Depth_R2  = round(a_sub["depth_mid_cm","SumOfSqs"] / cap_sub$tot.chi, 3),
    Depth_p   = a_sub["depth_mid_cm","Pr(>F)"]
  )
})

write_tsv(sens_multi, file.path(out_tab, "SuppTable_sensitivity_thresholds.tsv"))

# (c) Add Aitchison (CLR + Euclidean) as a companion sensitivity
#     pseudocount = 0.5; robust for sparse count matrices
X_counts <- round(X_rel * rowSums(X_rel_counts)) # need actual counts; adapt
clr_mat <- compositions::clr(X_counts + 0.5)
D_aitch <- dist(clr_mat)

cap_aitch <- capscale(D_aitch ~ EnvironmentCombined + depth_mid_cm +
                        Condition(Site_clean),
                      data = meta_mod)
anova(cap_aitch, by = "terms", permutations = 9999)

# (d) Verify kraken parsing before trusting extract_count
cat(krak %>% slice(1:3) %>% pull(R), sep = "\n")
cat(krak %>% slice(1:3) %>% pull(U), sep = "\n")
# If the string has multiple integers, str_extract("\\d+") is wrong.
# Safer:
extract_total <- function(x) {
  if (is.na(x)) return(NA_real_)
  nums <- str_extract_all(x, "\\d+")[[1]]
  if (length(nums) == 0) return(NA_real_)
  # If JSON-like {'root': N, 'Bacteria': M, ...}, root is the total.
  as.numeric(nums[1])
}

cat("\nManifest saved:", nrow(qc_manifest), "samples\n")
cat("No data:        ", sum(qc_manifest$no_data,  na.rm = TRUE), "\n")
cat("Low-read (<50k):", sum(qc_manifest$low_read, na.rm = TRUE), "\n")

# =============================================================================
# 15. Sensitivity analysis (low-read exclusion)
# NOTE: requires cap_p, cap_terms, meta_mod, X_rel from Fig1 script
#       Skip if running QC script standalone
# =============================================================================
if (exists("cap_p") && exists("meta_mod") && exists("X_rel")) {
  
  low_in_analysis <- qc_manifest %>%
    filter(sample %in% meta_mod$sample, low_read == TRUE) %>%
    pull(sample)
  
  cat("\nLow-read samples in analytical set:", length(low_in_analysis), "\n")
  
  meta_mod_highread <- meta_mod %>%
    filter(!sample %in% low_in_analysis)
  
  D_bc_highread <- vegdist(
    X_rel[meta_mod_highread$sample, , drop = FALSE],
    method = "bray"
  )
  
  set.seed(1)
  cap_highread   <- capscale(
    D_bc_highread ~ EnvironmentCombined + depth_mid_cm +
      Condition(Site_clean),
    data      = meta_mod_highread,
    sqrt.dist = TRUE
  )
  terms_highread <- anova(cap_highread, by = "terms",
                          permutations = 9999)
  
  sensitivity_table <- tibble(
    Model    = c(paste0("Full (n=", nrow(meta_mod), ")"),
                 paste0("High-read only (n=",
                        nrow(meta_mod_highread), ")")),
    Env_R2   = c(
      round(cap_terms["EnvironmentCombined","SumOfSqs"] /
              cap_p$tot.chi, 3),
      round(terms_highread["EnvironmentCombined","SumOfSqs"] /
              cap_highread$tot.chi, 3)
    ),
    Env_p    = c(
      cap_terms["EnvironmentCombined","Pr(>F)"],
      terms_highread["EnvironmentCombined","Pr(>F)"]
    ),
    Depth_R2 = c(
      round(cap_terms["depth_mid_cm","SumOfSqs"] /
              cap_p$tot.chi, 3),
      round(terms_highread["depth_mid_cm","SumOfSqs"] /
              cap_highread$tot.chi, 3)
    ),
    Depth_p  = c(
      cap_terms["depth_mid_cm","Pr(>F)"],
      terms_highread["depth_mid_cm","Pr(>F)"]
    )
  )
  
  cat("\n=== Sensitivity: full vs high-read only ===\n")
  print(sensitivity_table)
  
  write_tsv(sensitivity_table,
            file.path(out_tab, "SuppTable_sensitivity_lowread.tsv"))
  message("Sensitivity table saved")
  
} else {
  message("Skipping sensitivity analysis — run after Fig1 script")
}

# =============================================================================
# 16. Session snapshot
# =============================================================================
saveRDS(
  list(
    created          = Sys.time(),
    session_info     = sessionInfo(),
    qc_reviewer      = qc_reviewer,
    qc_manifest      = qc_manifest,
    depth_read_test  = depth_read_test,
    host_depth_test  = host_depth_test,
    reads_scale      = reads_scale,
    sample_order     = sample_order
  ),
  file.path(snap_dir, "QC_session_snapshot.rds")
)

# =============================================================================
# TAXPASTA keep0 (KRAKEN2-style cumulative profiles)
# =============================================================================
K <- read.delim(file.path(my_dir, "taxpasta_with_lineage.keep0.tsv"),
                check.names = FALSE, stringsAsFactors = FALSE)

tax_cols <- c("taxonomy_id","name","rank","domain","phylum","class","order","family","genus","species")
stopifnot(all(tax_cols %in% names(K)))
sample_cols <- setdiff(names(K), tax_cols)
stopifnot(length(sample_cols) > 0)

# =============================================================================
# SPECIES-ONLY (all domains) -> numeric counts
# =============================================================================
K_species <- K %>%
  filter(rank == "species",
         domain %in% c("Bacteria","Archaea","Eukaryota","Viruses")) %>%
  mutate(across(all_of(sample_cols), ~ suppressWarnings(as.numeric(.x))))

# Optional: drop obvious contaminants
drop_taxids <- c("9606","1707","69293")  # human, PhiX, stickleback
K_species <- K_species %>% filter(!(taxonomy_id %in% drop_taxids))

print(K_species %>% count(domain, sort = TRUE))

# =============================================================================
# NON-RAREFIED long table (species)
# =============================================================================
species_lookup <- K_species %>%
  select(taxonomy_id, name, domain, phylum, class, order, family, genus, species) %>%
  distinct()

species_long_nr <- K_species %>%
  select(taxonomy_id, all_of(sample_cols)) %>%
  pivot_longer(-taxonomy_id, names_to = "sample_raw", values_to = "reads") %>%
  mutate(reads = as.numeric(reads)) %>%
  filter(!is.na(reads), reads > 0) %>%
  left_join(species_lookup, by = "taxonomy_id") %>%
  mutate(sample = str_extract(sample_raw, "(SRR|ERR|DRR)\\d+"),
         sample = as.character(sample)) %>%
  filter(!is.na(sample)) %>%
  select(sample, taxonomy_id, name, domain, phylum, class, order, family, genus, species, reads)

# Join metadata ONCE here
species_long_nr <- species_long_nr %>%
  left_join(meta_clean, by = "sample")

# Keep only samples with known env (prevents later .x/.y column duplication bugs)
species_long_nr <- species_long_nr %>%
  filter(!is.na(EnvironmentCombined), EnvironmentCombined %in% env_order)

stopifnot(nrow(species_long_nr) > 0)

# Save
saveRDS(species_long_nr, file.path(out_rds_df, "2619_species_long_nr.rds"))

# Add per-sample totals for plotting convenience (same name you used)
species_long_nr2 <- species_long_nr %>%
  group_by(sample) %>%
  mutate(total_reads_sample = sum(reads, na.rm = TRUE),
         relAb = reads / total_reads_sample,
         percent = 100 * relAb) %>%
  ungroup()

saveRDS(species_long_nr2, file.path(out_rds_df, "2619_species_long_nr2.rds"))

# =============================================================================
# Collapse to genus/family/phylum WITHOUT rarefaction
#    IMPORTANT: do NOT left_join(meta_clean again (already present).
# =============================================================================
genus_long_nr <- species_long_nr %>%
  filter(!is.na(genus), genus != "") %>%
  group_by(sample, domain, genus) %>%
  summarise(reads = sum(reads, na.rm = TRUE), .groups = "drop") %>%
  rename(taxon = genus) %>%
  group_by(sample) %>%
  mutate(
    total_reads_sample = sum(reads, na.rm = TRUE),
    relAb = reads / total_reads_sample,
    percent = 100 * relAb
  ) %>%
  ungroup() 

genus_long_nr <- genus_long_nr %>%
  left_join(meta_clean, by = "sample")

family_long_nr <- species_long_nr %>%
  filter(!is.na(family), family != "") %>%
  group_by(sample, domain, family) %>%
  summarise(reads = sum(reads, na.rm = TRUE), .groups = "drop") %>%
  rename(taxon = family) %>%
  group_by(sample) %>%
  mutate(total_reads_sample = sum(reads, na.rm = TRUE),
         relAb = reads / total_reads_sample,
         percent = 100 * relAb) %>%
  ungroup() 

phylum_long_nr <- species_long_nr %>%
  filter(!is.na(phylum), phylum != "") %>%
  group_by(sample, domain, phylum) %>%
  summarise(reads = sum(reads, na.rm = TRUE), .groups = "drop") %>%
  rename(taxon = phylum) %>%
  group_by(sample) %>%
  mutate(total_reads_sample = sum(reads, na.rm = TRUE),
         relAb = reads / total_reads_sample,
         percent = 100 * relAb) %>%
  ungroup() 

saveRDS(genus_long_nr,  file.path(out_rds_df, "2619_genus_long_nr.rds"))
saveRDS(family_long_nr, file.path(out_rds_df, "2619_family_long_nr.rds"))
saveRDS(phylum_long_nr, file.path(out_rds_df, "2619_phylum_long_nr.rds"))

# =============================================================================
# Kraken classified % ~ depth (within-site Spearman)
# =============================================================================
classified_depth_test <- qc_reviewer %>%
  filter(!is.na(frac_classified), !is.na(depth_mid_cm)) %>%
  group_by(Site_clean) %>%
  summarise(
    n       = n(),
    rho     = suppressWarnings(cor(frac_classified, depth_mid_cm,
                                   method = "spearman")),
    p_value = suppressWarnings(cor.test(frac_classified, depth_mid_cm,
                                        method = "spearman",
                                        exact  = FALSE)$p.value),
    .groups = "drop"
  ) %>%
  mutate(p_adj       = p.adjust(p_value, method = "BH"),
         significant = p_adj < 0.05)

cat("\n=== Kraken classified % ~ depth (within-site Spearman) ===\n")
print(classified_depth_test)

# =============================================================================
# Kraken classified % ~ post-QC read count (reviewer anticipation:
#     is classification rate just a function of sequencing depth?)
# =============================================================================
classified_reads_test <- with(
  qc_reviewer %>% filter(!is.na(frac_classified),
                         !is.na(reads_after_hostremoval)),
  cor.test(frac_classified, reads_after_hostremoval,
           method = "spearman", exact = FALSE)
)

cat("\n=== Kraken classified % ~ post-QC reads (pooled Spearman) ===\n")
cat(sprintf("n = %d, rho = %.3f, p = %.3g\n",
            sum(!is.na(qc_reviewer$frac_classified) &
                  !is.na(qc_reviewer$reads_after_hostremoval)),
            classified_reads_test$estimate,
            classified_reads_test$p.value))

# =============================================================================
# Kraken classified % ~ environmental phase (Kruskal–Wallis)
# =============================================================================
classified_env_test <- kruskal.test(
  frac_classified ~ EnvironmentCombined,
  data = qc_reviewer %>% filter(!is.na(frac_classified))
)

cat("\n=== Kraken classified % ~ environment (Kruskal–Wallis) ===\n")
cat(sprintf("chi-sq = %.3f, df = %d, p = %.3g\n",
            classified_env_test$statistic,
            classified_env_test$parameter,
            classified_env_test$p.value))

saveRDS(
  list(
    created               = Sys.time(),
    session_info          = sessionInfo(),
    qc_reviewer           = qc_reviewer,
    qc_manifest           = qc_manifest,
    depth_read_test       = depth_read_test,
    host_depth_test       = host_depth_test,
    classified_depth_test = classified_depth_test,  # NEW
    classified_reads_test = classified_reads_test,  # NEW
    classified_env_test   = classified_env_test,    # NEW
    reads_scale           = reads_scale,
    sample_order          = sample_order
  ),
  file.path(snap_dir, "QC_session_snapshot.rds")
)

cat("\n=== Host fraction ~ depth ===\n")
print(host_depth_test)

# =============================================================================
# 5b. Read depth ~ EnvironmentCombined (KW + pairwise Wilcoxon)
#     This is the primary rarefaction-skipping justification:
#     sequencing effort must not be confounded with the biological grouping.
# =============================================================================
reads_env_kw <- kruskal.test(
  reads_after_hostremoval ~ EnvironmentCombined,
  data = qc_reviewer %>% filter(!is.na(reads_after_hostremoval))
)

reads_env_pairwise <- pairwise.wilcox.test(
  x       = qc_reviewer$reads_after_hostremoval[!is.na(qc_reviewer$reads_after_hostremoval)],
  g       = qc_reviewer$EnvironmentCombined[!is.na(qc_reviewer$reads_after_hostremoval)],
  p.adjust.method = "BH"
)

cat("\n=== Reads ~ EnvironmentCombined (KW) ===\n")
cat(sprintf("chi-sq = %.3f, df = %d, p = %.3g\n",
            reads_env_kw$statistic,
            reads_env_kw$parameter,
            reads_env_kw$p.value))
cat("Pairwise BH-adjusted Wilcoxon:\n")
print(reads_env_pairwise$p.value)

# Flag the outlier sample explicitly
outlier_read_threshold <- 5e6   # adjust to your data
outlier_samples <- qc_reviewer %>%
  filter(!is.na(reads_after_hostremoval),
         reads_after_hostremoval < outlier_read_threshold) %>%
  select(sample, Site_clean, EnvironmentCombined,
         depth_mid_cm, reads_after_hostremoval) %>%
  arrange(reads_after_hostremoval)

cat("\nSamples below", outlier_read_threshold, "reads:\n")
print(outlier_samples)
