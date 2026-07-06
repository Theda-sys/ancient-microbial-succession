# ============================================================
# MAG_authentication.R
#   pydamage_mean_p_weighted  = weighted mean of damage_model_p
#                             = MODELLED C→T DEAMINATION FREQUENCY
#                             = NOT predicted_accuracy
#   pydamage_mean_accuracy_weighted = weighted mean of predicted_accuracy
#                                   = model fit posterior (used as filter)
#
#   HC threshold ≥0.5 on damage_model_p = ≥50% modelled terminal deamination.
#   This is exceptional for sedaDNA. Justify explicitly in the manuscript.
#   Typical lacustrine sedaDNA: 0.10–0.30 (Domaizon et al. 2017 J Paleolimnol)
#   Your CtoT-0 raw rates (~0.30) are normal; damage_model_p is the fitted
#   asymptote and will always exceed the raw observed rate.
#
#   For the MAG-level damage plots, we need the raw CtoT-0..CtoT-12 columns
#   from the combined PyDamage TSV (combine_pydamage_fixed.sh output).
# ============================================================


suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(purrr)
  library(ggplot2)
  library(forcats)
  library(tibble)
  library(tidyr)
  library(stringr)
  library(patchwork)
})

# ============================================================
# 0. Paths — edit these
# ============================================================
base_dir <- normalizePath("~/Documents/UiO/Stickelbacks/manuscript_final/MAGs/", mustWork = TRUE)
out_fig  <- "/Users/tubartol/Documents/UiO/Stickelbacks/manuscript_final/figures" 
out_tab  <- "/Users/tubartol/Documents/UiO/Stickelbacks/manuscript_final/tabels"
out_rds  <- "/Users/tubartol/Documents/UiO/Stickelbacks/manuscript_final/dataframes"
my_tab   <- "/Users/tubartol/Documents/UiO/Stickelbacks/manuscript_final/my_tabels"
META_FILE  <- file.path(my_tab,"meta_clean.csv")
MAP_FILE   <- file.path(my_tab, "bin_name_mapping.tsv")
PD_COMBINED <- file.path(my_tab, "pydamage_all_contigs_combined.tsv")

env_order <- c("Marine", "Transient", "Freshwater")
cols_env  <- c(Marine = "#CD5C5C", Transient = "#71797E", Freshwater = "#4682B4")

# ============================================================
# 1. Metadata
# ============================================================

meta <- read.csv(META_FILE, stringsAsFactors = FALSE) %>%
  as_tibble() %>%
  mutate(SampleID = sample)

# ============================================================
# 2. Detect and read chunk directories
# ============================================================

chunk_file <- function(chunk_name, fname) file.path(base_dir, chunk_name, fname)

cand      <- list.dirs(base_dir, full.names = TRUE, recursive = FALSE)
is_chunk  <- grepl("(?i)chunk[_-]?0?\\d+$", basename(cand), perl = TRUE)
chunk_dirs <- cand[is_chunk]

if (length(chunk_dirs) == 0) {
  stop("No chunk directories detected under base_dir Available dirs:\n  ",
       paste(basename(cand), collapse = ", "))
}
CHUNKS <- basename(chunk_dirs)
message("Detected chunk directories: ", paste(CHUNKS, collapse = ", "))

# Diagnostic: check expected files
files_preview <- tibble(
  chunk          = CHUNKS,
  contig_exists  = map_lgl(CHUNKS, ~ file.exists(chunk_file(.x, "chunk_contigs.tsv"))),
  unweight_exists = map_lgl(CHUNKS, ~ file.exists(chunk_file(.x, "chunk_contigs_unweighted.tsv"))),
  mags_exists    = map_lgl(CHUNKS, ~ file.exists(chunk_file(.x, "chunk_MAGs.tsv")))
)
print(files_preview)

# Safe chunk reader
read_chunk_files <- function(chunk_name, base_dir = BASE_DIR) {
  safe_read <- function(path) {
    if (file.exists(path) && file.info(path)$size > 0)
      read_tsv(path, show_col_types = FALSE)
    else {
      warning("Missing or empty: ", path)
      NULL
    }
  }
  list(
    chunk    = chunk_name,
    contigs  = safe_read(chunk_file(chunk_name, "chunk_contigs.tsv")),
    unweight = safe_read(chunk_file(chunk_name, "chunk_contigs_unweighted.tsv")),
    mags     = safe_read(chunk_file(chunk_name, "chunk_MAGs.tsv"))
  )
}

chunk_data <- map(CHUNKS, ~ read_chunk_files(.x, BASE_DIR))
names(chunk_data) <- CHUNKS

n_contigs_read <- sum(map_int(chunk_data, ~ ifelse(is.null(.x$contigs),  0, nrow(.x$contigs))))
n_unw_read     <- sum(map_int(chunk_data, ~ ifelse(is.null(.x$unweight), 0, nrow(.x$unweight))))
n_mags_read    <- sum(map_int(chunk_data, ~ ifelse(is.null(.x$mags),     0, nrow(.x$mags))))
message("Contig rows (weighted): ", n_contigs_read,
        " | unweighted rows: ",     n_unw_read,
        " | MAG rows: ",            n_mags_read)

# ============================================================
# 3. Combine chunks
# ============================================================

present_chunks <- CHUNKS[map_lgl(chunk_data,
                                 ~ !is.null(.x$contigs) | !is.null(.x$unweight) | !is.null(.x$mags))]

if (length(present_chunks) == 0) stop("No readable chunk tables found.")

combine_field <- function(field) {
  map_dfr(present_chunks, ~ {
    df <- chunk_data[[.x]][[field]]
    if (is.null(df)) return(tibble())
    if (!"chunk" %in% names(df)) df <- mutate(df, chunk = .x)
    df
  }, .id = "from_chunk")
}

all_contigs    <- combine_field("contigs")
all_unweighted <- combine_field("unweight")
all_mags       <- combine_field("mags")

# ============================================================
# 4. Validate required columns
# ============================================================
required_contig_cols <- c("bin_first", "contig_len",
                          "pydamage_mean_p_weighted",
                          "pydamage_mean_accuracy_weighted",
                          "pydamage_sum_reads", "chunk")

missing_cols <- setdiff(required_contig_cols, colnames(all_contigs))
if (length(missing_cols) > 0)
  stop("Missing contig columns: ", paste(missing_cols, collapse = ", "))

if (!"bin" %in% colnames(all_mags))
  stop("MAG table must contain column 'bin'")

# ============================================================
# 5. Filter to binned contigs only
# ============================================================
valid_bins <- unique(all_mags$bin)

all_binned_contigs <- all_contigs %>%
  filter(bin_first %in% valid_bins)

stopifnot(!any(all_binned_contigs$bin_first == "unbinned"))

cat("Contigs before bin filter:", nrow(all_contigs), "\n")
cat("Contigs after bin filter: ", nrow(all_binned_contigs), "\n")

# ============================================================
# 6. Apply robust contig-level filters
# ============================================================
# Thresholds:
#   contig_len >= 1000         : removes short-fragment noise
#   pydamage_sum_reads >= 20   : minimum for stable damage estimation
#   pydamage_mean_accuracy >= 0.8 : PyDamage model confidence

robust_contigs <- all_binned_contigs %>%
  filter(
    contig_len >= 1000,
    pydamage_sum_reads >= 20,
    pydamage_mean_accuracy_weighted >= 0.8
  )

cat("Contigs after robustness filter:", nrow(robust_contigs), "\n")

loss_fraction <- 1 - nrow(robust_contigs) / nrow(all_binned_contigs)
cat("Fraction removed by robustness filter:", round(loss_fraction, 3), "\n")
if (loss_fraction > 0.6) warning("More than 60% of contigs removed — check damage thresholds.")

# ============================================================
# 7. Check for short-contig length bias
# ============================================================

cor_len_damage <- cor.test(
  robust_contigs$contig_len,
  robust_contigs$pydamage_mean_p_weighted,
  method = "spearman", use = "complete.obs"
)
cat("Spearman rho (contig length vs damage):", round(cor_len_damage$estimate, 4),
    " p =", signif(cor_len_damage$p.value, 3), "\n")
# rho ~ 0.053 → no meaningful length bias

# ============================================================
# 1. Metadata
# ============================================================

meta <- read.csv(META_FILE, stringsAsFactors = FALSE) %>%
  as_tibble() %>%
  mutate(SampleID = sample)

# ============================================================
# 8. Compute MAG-level weighted deamination score
# ============================================================
# Estimator: read-count-weighted mean of per-contig damage_model_p.
# This is a mean-of-means (damage_model_p is itself a fitted parameter
# per contig). Describe in methods as:
# "read-count-weighted mean of per-contig PyDamage modelled terminal
# C→T deamination frequency (damage_model_p)."

weighted_sd <- function(x, w) {
  # Weighted standard deviation; returns NA for single-contig MAGs
  w  <- w[!is.na(x)]
  x  <- x[!is.na(x)]
  if (length(x) < 2) return(NA_real_)
  xbar <- weighted.mean(x, w)
  sqrt(sum(w * (x - xbar)^2) / sum(w))
}

compute_mag_damage <- function(contigs_df) {
  contigs_df %>%
    group_by(bin_first, chunk) %>%
    summarise(
      mag_damage_p        = sum(pydamage_mean_p_weighted * pydamage_sum_reads,
                                na.rm = TRUE) /
        sum(pydamage_sum_reads, na.rm = TRUE),
      mag_damage_p_sd     = weighted_sd(pydamage_mean_p_weighted,
                                        pydamage_sum_reads),
      mag_accuracy_mean   = sum(pydamage_mean_accuracy_weighted * pydamage_sum_reads,
                                na.rm = TRUE) /
        sum(pydamage_sum_reads, na.rm = TRUE),
      total_reads_mag     = sum(pydamage_sum_reads, na.rm = TRUE),
      n_contigs           = n(),
      .groups             = "drop"
    )
}

mag_damage_weighted <- compute_mag_damage(robust_contigs)

# ============================================================
# 9. Join with MAG QC metrics
# ============================================================
# FIXED: extract SampleID robustly — handles both SRR and ERR accessions,
# and falls back to NA (not the full bin name) on no match.

mag_full <- all_mags %>%
  left_join(mag_damage_weighted, by = c("bin" = "bin_first", "chunk" = "chunk")) %>%
  mutate(
    SampleID = str_extract(bin, "[SE]RR[0-9]+")  # NA if no match, not full bin name
  ) %>%
  left_join(meta, by = "SampleID")

n_no_damage  <- sum(is.na(mag_full$mag_damage_p))
n_no_sample  <- sum(is.na(mag_full$SampleID))
n_no_env     <- sum(is.na(mag_full$EnvironmentCombined))
cat("Bins without damage estimate:", n_no_damage, "\n")
cat("Bins without SRR match:",       n_no_sample, "\n")
cat("Bins without environment:",     n_no_env,    "\n")

if (n_no_env > 0)
  warning(n_no_env, " bins have no environment — check SampleID extraction and meta join.")

cat("\n── MAG QC summary (all bins) ──\n")
mag_full %>%
  select(bin, SCG_completeness, SCG_redundancy, mag_damage_p, total_reads_mag) %>%
  summary() %>%
  print()

# Distribution check — confirm damage_model_p range
cat("\n── damage_model_p deciles (should be 0.10–0.83 for sedaDNA) ──\n")
print(quantile(mag_full$mag_damage_p, probs = seq(0, 1, 0.1), na.rm = TRUE))
# ============================================================
# 10. Define high-confidence (HC) ancient MAGs
# ============================================================
# Criteria:
#   SCG_completeness >= 70%           MIMAG medium-quality floor
#   SCG_redundancy   <= 5%            contamination control
#   mag_damage_p     >= 0.5           modelled terminal deamination frequency
#                                     ≥50% is exceptional — justify in methods.
#                                     Consider lowering to ≥0.20–0.25 if
#                                     reviewer challenges this.
#   total_reads_mag  >= 100           minimum coverage floor
#
# Archaeal MAGs caveat: CheckM2 SCG completeness can be systematically
#    underestimated for Bathyarchaeia due to phylogenetic distance from
#    marker reference sets (Chklovski et al. 2023 Nat Methods 20:1203).
#    Acknowledge in manuscript.

hc_criteria <- function(df) {
  df %>%
    filter(
      SCG_completeness >= 70,
      SCG_redundancy   <= 5,
      mag_damage_p     >= 0.5,
      total_reads_mag  >= 100
    )
}

ancient_hq <- hc_criteria(mag_full)

cat("High-confidence ancient MAGs:", nrow(ancient_hq), "\n")

mag_full_hc <- mag_full %>%
  semi_join(ancient_hq %>% select(bin), by = "bin")

cat("\nHC MAG breakdown by environment:\n")
print(table(mag_full_hc$EnvironmentCombined))

# ============================================================
# 11. Sensitivity analysis — contig length threshold
# ============================================================
# FIXED: joins now include total_reads_mag so the HC read-count
# filter (>= 100) actually fires. Previous version silently dropped
# this column and inflated HC counts.

make_filtered <- function(len_min) {
  all_binned_contigs %>%
    filter(
      pydamage_sum_reads              >= 20,
      pydamage_mean_accuracy_weighted >= 0.8,
      contig_len                      >= len_min
    )
}

hc_n <- function(len_min) {
  mag_dmg <- compute_mag_damage(make_filtered(len_min))
  
  mag_joined <- all_mags %>%
    left_join(mag_dmg, by = c("bin" = "bin_first", "chunk" = "chunk"))
  
  # All four HC criteria including total_reads_mag
  mag_joined %>%
    filter(
      SCG_completeness >= 70,
      SCG_redundancy   <= 5,
      mag_damage_p     >= 0.5,
      !is.na(total_reads_mag),
      total_reads_mag  >= 100
    ) %>%
    nrow()
}

hc_counts <- tibble(
  filter    = c("A: no minimum", "B: ≥500 bp", "C: ≥1000 bp"),
  len_min   = c(0L, 500L, 1000L),
  n_contigs = map_int(c(0L, 500L, 1000L), ~ nrow(make_filtered(.x))),
  n_hc_mags = map_int(c(0L, 500L, 1000L), hc_n)
)

cat("\n── Sensitivity: HC MAG count by contig length filter ──\n")
print(hc_counts)
# write_csv(hc_counts, file.path(out_tab, "hc_counts_by_filter.csv"))

# ============================================================
# 12. Reads vs damage correlation (coverage–damage confound)
# ============================================================
# Three alternative explanations (all plausible, none mutually exclusive):
# 1. Coverage dilution: more reads → better resolution of undamaged interior
#    positions within PyDamage's decay model → lower fitted asymptote p.
# 2. Age confound: older (higher damage) sediments may yield lower-complexity
#    libraries with fewer reads mapping per MAG — a sampling artefact.
# 3. Aligner bias: heavily deaminated reads have lower mapQ under BWA-MEM
#    (Briggs et al. 2007 PNAS 104:14616), reducing observed read counts
#    for more damaged MAGs.
# Report in manuscript with acknowledgment of confounders, NOT dismissed.

cor_reads_damage <- cor.test(
  mag_full$total_reads_mag,
  mag_full$mag_damage_p,
  method = "spearman", use = "complete.obs"
)
cat("\nSpearman rho (reads vs damage_model_p):",
    round(cor_reads_damage$estimate, 4),
    " p =", signif(cor_reads_damage$p.value, 3), "\n")

# ============================================================
# 13. Per-MAG contig damage stats (for figures)
# ============================================================

robust_contigs_meta <- robust_contigs %>%
  mutate(SampleID = str_extract(bin_first, "[SE]RR[0-9]+")) %>%
  left_join(meta, by = "SampleID")

mag_contig_stats <- robust_contigs_meta %>%
  group_by(bin_first) %>%
  summarise(
    mean_damage_p  = weighted.mean(pydamage_mean_p_weighted,
                                   pydamage_sum_reads, na.rm = TRUE),
    sd_damage_p    = weighted_sd(pydamage_mean_p_weighted,
                                 pydamage_sum_reads),
    n_contigs      = n(),
    total_reads    = sum(pydamage_sum_reads, na.rm = TRUE),
    .groups        = "drop"
  ) %>%
  left_join(
    mag_full %>% select(bin, mag_damage_p, SCG_completeness,
                        total_reads_mag, EnvironmentCombined),
    by = c("bin_first" = "bin")
  ) %>%
  filter(!is.na(mag_damage_p)) %>%
  arrange(desc(mag_damage_p))

# ============================================================
# 14. Load bin name mapping (short labels)
# ============================================================
if (file.exists(MAP_FILE)) {
  mapping <- read_tsv(MAP_FILE, show_col_types = FALSE)
} else {
  warning("bin_name_mapping.tsv not found — using full bin names.")
  all_bins <- unique(c(mag_full$bin, mag_contig_stats$bin_first))
  mapping  <- tibble(original = all_bins, short = all_bins)
}

apply_mapping <- function(df, col) {
  df %>%
    mutate(original = .data[[col]]) %>%
    left_join(mapping, by = "original")
}

mag_full         <- apply_mapping(mag_full,         "bin")
mag_contig_stats <- apply_mapping(mag_contig_stats, "bin_first")
robust_contigs_meta <- apply_mapping(robust_contigs_meta, "bin_first")

hc_bins_original <- ancient_hq$bin
hc_bins_short    <- mapping$short[mapping$original %in% hc_bins_original]

# ============================================================
# 15. Figures A–D: MAG QC overview
# ============================================================
# ── Panel A: Completeness vs damage_model_p — all MAGs ─────

# are correctly coloured regardless of shape type.
pA <- mag_full %>%
  mutate(is_HC = bin %in% hc_bins_original) %>%
  ggplot(aes(
    x     = SCG_completeness,
    y     = mag_damage_p,
    colour = EnvironmentCombined,
    shape = is_HC
  )) +
  geom_hline(yintercept = 0.5,  linetype = "dashed", colour = "grey50") +
  geom_vline(xintercept = 70,   linetype = "dashed", colour = "grey50") +
  geom_point(alpha = 0.85, size = 3.5) +
  scale_colour_manual(values = cols_env, drop = FALSE, name = "Environment") +
  scale_shape_manual(
    values = c(`TRUE` = 16, `FALSE` = 17),
    labels = c(`TRUE` = "HC MAG", `FALSE` = "Below threshold"),
    name   = NULL
  ) +
  labs(
    x = "SCG completeness (%)",
    y = "MAG-level modelled terminal\ndeamination frequency (damage_model_p)"
  ) +
  theme_bw(base_size = 11) +
  theme(panel.grid = element_blank(), legend.position = "right")

# ── Panel B: HC MAG damage bars ─────────────────────────────

plot_bins_hc <- mag_contig_stats %>%
  filter(bin_first %in% hc_bins_original) %>%
  mutate(
    bin_label   = fct_reorder(short, mag_damage_p),
    environment = factor(EnvironmentCombined, levels = env_order)
  )

pB <- ggplot(plot_bins_hc,
             aes(x = bin_label, y = mag_damage_p, fill = environment)) +
  geom_col(alpha = 0.9, colour = "black", linewidth = 0.3) +
  geom_errorbar(
    aes(ymin = pmax(mag_damage_p - sd_damage_p, 0, na.rm = TRUE),
        ymax = mag_damage_p + sd_damage_p),
    width = 0.3, colour = "black", na.rm = TRUE
  ) +
  geom_hline(yintercept = 0.5, linetype = "dashed", colour = "grey50") +
  coord_flip() +
  scale_fill_manual(values = cols_env, drop = FALSE, name = "Environment") +
  scale_y_continuous(limits = c(0, 1), labels = scales::percent_format()) +
  labs(
    x = NULL,
    y = "Modelled terminal deamination frequency\n(damage_model_p, mean ± SD)"
  ) +
  theme_bw(base_size = 10) +
  theme(
    panel.grid.major.y = element_blank(),
    axis.text.y        = element_text(size = 8),
    legend.position    = "none"
  )

# ── Panel C: Per-contig violin ───────────────────────────────

contigs_hc <- robust_contigs_meta %>%
  filter(bin_first %in% hc_bins_original) %>%
  mutate(bin_label = factor(short, levels = levels(plot_bins_hc$bin_label)))

pC <- ggplot(contigs_hc,
             aes(x = bin_label, y = pydamage_mean_p_weighted,
                 fill = EnvironmentCombined)) +
  geom_violin(scale = "width", colour = NA, alpha = 0.6) +
  geom_jitter(width = 0.15, height = 0, size = 0.5, alpha = 0.4) +
  geom_hline(yintercept = 0.5, linetype = "dashed", colour = "grey50") +
  coord_flip() +
  scale_fill_manual(values = cols_env, drop = FALSE, name = "Environment") +
  scale_y_continuous(limits = c(0, 1), labels = scales::percent_format()) +
  labs(
    x = NULL,
    y = "Per-contig damage_model_p"
  ) +
  theme_bw(base_size = 10) +
  theme(
    panel.grid.major.y = element_blank(),
    axis.text.y        = element_blank(),
    axis.ticks.y       = element_blank(),
    legend.position    = "none"
  )

# ── Panel D: SCG QC scatter ─────────────────────────────────

pD <- ggplot(mag_full,
             aes(x = SCG_completeness, y = SCG_redundancy,
                 colour = EnvironmentCombined, shape = EnvironmentCombined)) +
  geom_vline(xintercept = 70, linetype = "dashed", colour = "grey60") +
  geom_vline(xintercept = 90, linetype = "dotted", colour = "grey60") +
  geom_hline(yintercept = 5,  linetype = "dashed", colour = "grey60") +
  geom_point(size = 3.5, alpha = 0.9) +
  scale_colour_manual(values = cols_env, drop = FALSE, name = "Environment") +
  scale_shape_manual(
    values = c(Marine = 16, Transient = 17, Freshwater = 15),
    name   = "Environment"
  ) +
  labs(x = "SCG completeness (%)", y = "SCG redundancy (%)") +
  theme_bw(base_size = 11) +
  theme(panel.grid = element_blank())

fig_mags <- (pA | pD) / (pB | pC) +
  plot_layout(guides = "collect") &
  theme(legend.position = "bottom")

ggsave(file.path(out_fig, "fig_MAG_QC_combined.svg"),
       fig_mags, width = 14, height = 10)
ggsave(file.path(out_fig, "fig_MAG_QC_combined.pdf"),
       fig_mags, width = 14, height = 10)

ggsave(file.path(out_fig, "pA_completeness_vs_damage.svg"),  pA, width = 6,  height = 4)
ggsave(file.path(out_fig, "pB_hc_mag_damage_bars.svg"),      pB, width = 5,  height = 7)
ggsave(file.path(out_fig, "pC_contig_violin.svg"),           pC, width = 4,  height = 7)
ggsave(file.path(out_fig, "pD_scg_qc.svg"),                  pD, width = 5,  height = 4)


# ============================================================
# 17. Save tables
# ============================================================
# write_tsv(mag_full,            file.path(out_tab, "mag_full_with_metadata.tsv"))
# write_tsv(mag_full_hc,         file.path(out_tab, "mag_full_hc.tsv"))
# write_csv(mag_contig_stats,    file.path(out_tab, "mag_contig_damage_stats_shortnames.csv"))
# write_tsv(robust_contigs_meta, file.path(out_tab, "robust_contigs_with_metadata.tsv"))
# writeLines(unique(ancient_hq$bin),
#            file.path(out_tab, "HC_bin_names.txt"))

# ============================================================
# 18. RDS snapshot
# ============================================================

saveRDS(
  list(
    all_contigs          = all_contigs,
    all_binned_contigs   = all_binned_contigs,
    robust_contigs       = robust_contigs_meta,
    mag_full             = mag_full,
    mag_full_hc          = mag_full_hc,
    ancient_hq           = ancient_hq,
    mag_contig_stats     = mag_contig_stats,
    hc_counts            = hc_counts,
    mapping              = mapping,
    meta                 = meta
  ),
  # file = file.path(out_rds, "MAG_authentication_snapshot.rds")
)

# ============================================================
# Load PyDamage combined TSV and snapshot
# Paste output here before running Step 2
# ============================================================
RDS_FILE    <- file.path(out_rds, "MAG_authentication_snapshot.rds")

# Load raw PyDamage
pd <- read_tsv(PD_COMBINED, show_col_types = FALSE)

# Load snapshot
snap <- readRDS(RDS_FILE)

# ── What do we have? ──
cat("=== PyDamage TSV ===\n")
cat("Rows:   ", nrow(pd), "\n")
cat("Cols:   ", ncol(pd), "\n")
cat("Chunks present: ", paste(sort(unique(pd$chunk)), collapse = ", "), "\n")

cat("\n=== Snapshot objects ===\n")
cat("HC bins:         ", length(snap$ancient_hq$bin), "\n")
cat("all_binned rows: ", nrow(snap$all_binned_contigs), "\n")

cat("\n=== Column 1 of all_binned_contigs ===\n")
cat(colnames(snap$all_binned_contigs)[1], "\n")
cat("First 3 values:\n")
print(head(snap$all_binned_contigs[[1]], 3))

cat("\n=== First 3 values of pd$reference ===\n")
print(head(pd$reference, 3))

cat("\n=== Do contig names match between pd and all_binned_contigs? ===\n")
n_match <- sum(pd$reference %in% snap$all_binned_contigs[[1]])
cat("pd rows with reference matching all_binned_contigs contig col:", 
    n_match, "of", nrow(pd), "\n")
# Problem 1: find the contig name column in all_binned_contigs
cat("=== All columns in all_binned_contigs ===\n")
print(colnames(snap$all_binned_contigs))

cat("\n=== First 2 rows ===\n")
print(head(snap$all_binned_contigs, 2))

# Which column holds k141_* names?
cat("\n=== Searching for k141_* column ===\n")
for (col in colnames(snap$all_binned_contigs)) {
  ex <- as.character(snap$all_binned_contigs[[col]])[1:5]
  if (any(grepl("^k141_", ex))) {
    cat("FOUND contig column:", col, "\n")
    cat("Example values:", paste(ex, collapse=", "), "\n")
  }
}

# Problem 2: does chunk_03 have any MAGs in the snapshot?
cat("\n=== MAGs per chunk in snapshot ===\n")
print(table(snap$all_mags$chunk))

cat("\n=== HC MAGs per chunk ===\n")
print(table(str_extract(snap$ancient_hq$bin, "chunk_0[0-9]")))

cat("\n=== chunk_03 in snap$all_mags? ===\n")
cat(sum(grepl("chunk_03", snap$all_mags$chunk)), "MAGs from chunk_03\n")
cat(sum(grepl("chunk_03", snap$ancient_hq$bin)), "HC MAGs from chunk_03\n")

# ============================================================
# Fix chunk labels then rejoin
# ============================================================
# Show the mismatch clearly
contig_bin <- snap$all_binned_contigs %>%
  transmute(
    contig    = contig,      # no .data[[contig_col]] indirection needed
    chunk     = chunk,
    bin_first = bin_first
  )
cat("pd chunks:        ", paste(sort(unique(pd$chunk)),         collapse=", "), "\n")
cat("contig_bin chunks:", paste(sort(unique(contig_bin$chunk)), collapse=", "), "\n")

# Fix: normalise both to lowercase "chunk_00" style
normalise_chunk <- function(x) {
  x %>%
    str_to_lower() %>%                        # Chunk00 → chunk00
    str_replace("chunk(\\d+)", "chunk_\\1") %>%  # chunk00 → chunk_0X
    # pad single digit: chunk_0 → chunk_00, chunk_1 → chunk_01 etc
    str_replace("chunk_(\\d)$", "chunk_0\\1")
}

cat("\n=== After normalisation ===\n")
cat("pd chunks:        ", paste(sort(unique(normalise_chunk(pd$chunk))),         collapse=", "), "\n")
cat("contig_bin chunks:", paste(sort(unique(normalise_chunk(contig_bin$chunk))), collapse=", "), "\n")

# Apply normalisation
pd2         <- pd         %>% mutate(chunk = normalise_chunk(chunk))
contig_bin2 <- contig_bin %>% mutate(chunk = normalise_chunk(chunk))

# Rejoin
pd_binned <- pd2 %>%
  inner_join(contig_bin2,
             by = c("reference" = "contig", "chunk" = "chunk"))

cat("\n=== Join result after fix ===\n")
cat("Rows matched:           ", nrow(pd_binned), "\n")
cat("Unique bins represented:", n_distinct(pd_binned$bin_first), "\n")
cat("pd rows with NO match:  ", nrow(pd) - nrow(pd_binned), "\n")

cat("\n=== First 3 matched rows ===\n")
print(pd_binned %>% 
        select(chunk, reference, bin_first,
               nb_reads_aligned, `CtoT-0`,
               damage_model_p, predicted_accuracy) %>%
        head(3))


# ============================================================
# Apply filters, restrict to HC MAGs, check counts
# ============================================================

cat("=== Before any filters ===\n")
cat("Rows:", nrow(pd_binned), "\n")
cat("Unique contigs:", n_distinct(pd_binned$reference), "\n")
cat("Unique bins:   ", n_distinct(pd_binned$bin_first), "\n")

# Apply the same three filters as the main script
pd_filt <- pd_binned %>%
  filter(
    reflen             >= 1000,
    nb_reads_aligned   >= 20,
    predicted_accuracy >= 0.8
  )

cat("\n=== After filters (len>=1000, reads>=20, accuracy>=0.8) ===\n")
cat("Rows:", nrow(pd_filt), "\n")
cat("Unique contigs:", n_distinct(pd_filt$reference), "\n")
cat("Unique bins:   ", n_distinct(pd_filt$bin_first), "\n")

# Restrict to HC MAGs only
hc_bins <- snap$ancient_hq$bin

pd_hc <- pd_filt %>%
  filter(bin_first %in% hc_bins)

cat("\n=== After restricting to HC MAGs ===\n")
cat("Rows:", nrow(pd_hc), "\n")
cat("Unique contigs:", n_distinct(pd_hc$reference), "\n")
cat("HC bins with data:", n_distinct(pd_hc$bin_first), "\n")
cat("HC bins expected: ", length(hc_bins), "\n")

# Any HC bins with NO data after filtering?
missing <- setdiff(hc_bins, unique(pd_hc$bin_first))
if (length(missing) == 0) {
  cat("All HC bins have filtered contigs\n")
} else {
  cat("HC bins with NO filtered contigs:\n")
  print(missing)
}

# Quick look at the CtoT-0 distribution already
cat("\n=== CtoT-0 summary in HC MAG contigs ===\n")
print(summary(pd_hc$`CtoT-0`))

cat("\n=== damage_model_p summary in HC MAG contigs ===\n")
print(summary(pd_hc$damage_model_p))

# ============================================================
# Compute weighted mean CtoT-0 per HC MAG
# ============================================================

# Weighted SD helper
wsd <- function(x, w) {
  w <- w[!is.na(x)]; x <- x[!is.na(x)]
  if (length(x) < 2) return(NA_real_)
  xbar <- weighted.mean(x, w)
  sqrt(sum(w * (x - xbar)^2) / sum(w))
}

mag_ctot <- pd_hc %>%
  group_by(bin_first) %>%
  summarise(
    ctot0_mean   = weighted.mean(`CtoT-0`, nb_reads_aligned, na.rm = TRUE),
    ctot0_sd     = wsd(`CtoT-0`, nb_reads_aligned),
    ctot0_median = median(`CtoT-0`, na.rm = TRUE),
    n_contigs    = n_distinct(reference),
    total_reads  = sum(nb_reads_aligned, na.rm = TRUE),
    .groups      = "drop"
  ) %>%
  left_join(
    snap$mag_full %>% select(bin, EnvironmentCombined, 
                             SCG_completeness, SCG_redundancy, short),
    by = c("bin_first" = "bin")
  ) %>%
  mutate(environment = factor(EnvironmentCombined, levels = env_order)) %>%
  arrange(desc(ctot0_mean))

cat("=== CtoT-0 per HC MAG (sorted high to low) ===\n")
print(mag_ctot %>% select(short, environment, ctot0_mean, 
                          ctot0_sd, ctot0_median, n_contigs))

cat("\n=== Summary of ctot0_mean across 26 HC MAGs ===\n")
print(summary(mag_ctot$ctot0_mean))

cat("\n=== Any MAG above 0.40? ===\n")
high <- mag_ctot %>% filter(ctot0_mean > 0.40)
if (nrow(high) == 0) {
  cat("No MAG exceeds 0.40 — all values in normal sedaDNA range\n")
} else {
  cat(nrow(high), "MAG(s) above 0.40:\n")
  print(high %>% select(short, environment, ctot0_mean, n_contigs))
}

# ============================================================
# Combined HC MAG summary table
# ============================================================

cols_env  <- c(Marine = "#CD5C5C", Transient = "#71797E", Freshwater = "#4682B4")
env_order <- c("Marine", "Transient", "Freshwater")

hc_table <- mag_ctot %>%
  left_join(
    snap$ancient_hq %>% select(bin,
                               mag_damage_p, total_reads_mag),
    by = c("bin_first" = "bin")
  ) %>%
  select(
    MAG          = short,
    Environment  = environment,
    Completeness = SCG_completeness,
    Redundancy   = SCG_redundancy,
    N_contigs    = n_contigs,
    Total_reads  = total_reads,
    CtoT0_mean   = ctot0_mean,
    CtoT0_sd     = ctot0_sd,
    CtoT0_median = ctot0_median
  ) %>%
  mutate(across(where(is.numeric), ~ round(.x, 3))) %>%
  arrange(Environment, desc(CtoT0_mean))

cat("=== HC MAG QC table (26 rows) ===\n")
print(hc_table, n = 26)

# write_csv(hc_table, file.path(out_tab, "HC_MAG_QC_summary.csv"))
# ============================================================
# Bar chart: CtoT-0 per HC MAG
# ============================================================

p_bar <- mag_ctot %>%
  mutate(bin_label = fct_reorder(short, ctot0_mean)) %>%
  ggplot(aes(x = bin_label, y = ctot0_mean, fill = environment)) +
  geom_col(alpha = 0.9, colour = "black", linewidth = 0.3) +
  geom_errorbar(
    aes(ymin = pmax(ctot0_mean - ctot0_sd, 0),
        ymax = ctot0_mean + ctot0_sd),
    width = 0.3, colour = "black", na.rm = TRUE
  ) +
  geom_hline(yintercept = 0.05, linetype = "dashed",
             colour = "grey40", linewidth = 0.5) +
  annotate("text", x = 0.7, y = 0.055,
           label = "background (~5%)", hjust = 0,
           size = 2.8, colour = "grey40") +
  coord_flip() +
  scale_fill_manual(values = cols_env, name = "Environment") +
  scale_y_continuous(
    labels = scales::percent_format(accuracy = 1),
    limits = c(0, 0.35),
    expand = c(0, 0)
  ) +
  labs(
    x = NULL,
    y = "Weighted mean CtoT-0 (± weighted SD)"
  ) +
  theme_bw(base_size = 11) +
  theme(
    panel.grid.major.y = element_blank(),
    panel.grid.minor   = element_blank(),
    axis.text.y        = element_text(size = 8),
    legend.position    = "bottom"
  )

print(p_bar)
ggsave(file.path(out_fig, "pB_ctot0_bars_HC_MAGs.pdf"),
       p_bar, width = 6, height = 8)
ggsave(file.path(out_fig, "pB_ctot0_bars_HC_MAGs.svg"),
       p_bar, width = 6, height = 8)

# ============================================================
# CtoT decay curves per HC MAG (positions 0-12)
# ============================================================
ctot_cols <- paste0("CtoT-", 0:12)

# Per-MAG median + IQR per position
decay_summary <- pd_hc %>%
  select(bin_first, reference, nb_reads_aligned, all_of(ctot_cols)) %>%
  pivot_longer(
    cols      = all_of(ctot_cols),
    names_to  = "pos_str",
    values_to = "freq"
  ) %>%
  mutate(position = as.integer(str_remove(pos_str, "CtoT-")) + 1L) %>%
  left_join(
    snap$mag_full %>% select(bin, short, EnvironmentCombined),
    by = c("bin_first" = "bin")
  ) %>%
  group_by(short, EnvironmentCombined, position) %>%
  summarise(
    med = median(freq, na.rm = TRUE),
    q25 = quantile(freq, 0.25, na.rm = TRUE),
    q75 = quantile(freq, 0.75, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(environment = factor(EnvironmentCombined, levels = env_order))

# Order facets by ctot0_mean (same order as bar chart)
facet_order <- mag_ctot %>%
  arrange(desc(ctot0_mean)) %>%
  pull(short)

decay_summary <- decay_summary %>%
  mutate(short = factor(short, levels = facet_order))

p_decay <- ggplot(decay_summary,
                  aes(x = position, colour = environment,
                      fill = environment)) +
  geom_ribbon(aes(ymin = q25, ymax = q75),
              alpha = 0.2, colour = NA) +
  geom_line(aes(y = med), linewidth = 0.9) +
  geom_hline(yintercept = 0.05, linetype = "dashed",
             colour = "grey50", linewidth = 0.3) +
  facet_wrap(~ short, ncol = 4) +
  scale_colour_manual(values = cols_env, name = "Environment") +
  scale_fill_manual(values   = cols_env, name = "Environment") +
  scale_y_continuous(
    labels = scales::percent_format(accuracy = 1),
    limits = c(0, NA)
  ) +
  scale_x_continuous(breaks = c(1, 5, 10, 13)) +
  labs(
    x = "Position from 5′ read end (bp)",
    y = "C→T substitution frequency (median ± IQR)"
  ) +
  theme_bw(base_size = 9) +
  theme(
    strip.background = element_rect(fill = "grey92", colour = NA),
    strip.text       = element_text(size = 7),
    panel.grid       = element_blank(),
    legend.position  = "bottom"
  )

print(p_decay)
ggsave(file.path(out_fig, "pE_ctot_decay_HC_MAGs.pdf"),
       p_decay,
       width  = 14,
       height = ceiling(length(hc_bins) / 4) * 3 + 2)
ggsave(file.path(out_fig, "pE_ctot_decay_HC_MAGs.svg"),
       p_decay,
       width  = 14,
       height = ceiling(length(hc_bins) / 4) * 3 + 2)
# ============================================================
# damage_model_p vs CtoT-0 scatter
#           One panel per HC MAG, shows the overfitting clearly
#           This goes in Supplementary to justify the switch
# ============================================================
p_scatter <- pd_hc %>%
  left_join(snap$mag_full %>% select(bin, short, EnvironmentCombined),
            by = c("bin_first" = "bin")) %>%
  mutate(short = factor(short, levels = facet_order)) %>%
  ggplot(aes(x = `CtoT-0`, y = damage_model_p,
             colour = EnvironmentCombined)) +
  geom_point(alpha = 0.3, size = 0.6) +
  geom_abline(slope = 1, intercept = 0,
              linetype = "dashed", colour = "grey40",
              linewidth = 0.4) +
  facet_wrap(~ short, ncol = 4) +
  scale_colour_manual(values = cols_env, name = "Environment") +
  scale_x_continuous(labels = scales::percent_format(accuracy = 1),
                     limits = c(0, 0.9)) +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1),
                     limits = c(0, 1)) +
  labs(
    x = "CtoT-0 (raw observed terminal C→T)",
    y = "damage_model_p (PyDamage fitted asymptote)"
  ) +
  theme_bw(base_size = 9) +
  theme(
    strip.background = element_rect(fill = "grey92", colour = NA),
    strip.text       = element_text(size = 7),
    panel.grid       = element_blank(),
    legend.position  = "bottom"
  )

print(p_scatter)
ggsave(file.path(out_fig, "pS_model_vs_raw_damage.pdf"),
       p_scatter,
       width  = 14,
       height = ceiling(length(hc_bins) / 4) * 3 + 2)
# ============================================================
# Apply CtoT-0 threshold, inspect the 3 removals,
#           finalise HC MAG set
# ============================================================
# What are the exact values for the bottom 3?
cat("=== Bottom 5 MAGs by CtoT-0 ===\n")
print(mag_ctot %>% 
        arrange(ctot0_mean) %>% 
        select(short, environment, ctot0_mean, ctot0_sd, 
               ctot0_median, n_contigs) %>% 
        head(5))

# Natural break in the data?
cat("\n=== Full distribution sorted ascending ===\n")
print(mag_ctot %>% 
        arrange(ctot0_mean) %>% 
        select(short, ctot0_mean) %>%
        mutate(ctot0_mean = round(ctot0_mean, 3)))

# Apply CtoT-0 >= 0.10 threshold
# 0.10 = 2x background (0.05); standard in aDNA literature
# (Briggs et al. 2007 PNAS 104:14616; Warinner et al. 2017 Nat Protoc 12:1775)
ctot0_threshold <- 0.10

mag_ctot_hc <- mag_ctot %>%
  filter(ctot0_mean >= ctot0_threshold)

cat("\n=== MAGs REMOVED by CtoT-0 >=", ctot0_threshold, "filter ===\n")
removed <- mag_ctot %>% filter(ctot0_mean < ctot0_threshold)
print(removed %>% select(short, environment, ctot0_mean, n_contigs))

cat("\n=== MAGs RETAINED ===\n")
cat("n =", nrow(mag_ctot_hc), "\n")

cat("\n=== Retained: breakdown by environment ===\n")
print(table(mag_ctot_hc$environment))

cat("\n=== CtoT-0 summary — retained MAGs ===\n")
print(summary(mag_ctot_hc$ctot0_mean))

# Check: do the removed MAGs also fail other QC?
cat("\n=== QC metrics for removed MAGs ===\n")
snap$ancient_hq %>%
  filter(bin %in% removed$bin_first) %>%
  select(bin, SCG_completeness, SCG_redundancy, 
         mag_damage_p, total_reads_mag) %>%
  print()

# The three removed MAGs are the most important finding of this QC step. Look at their metrics:
  
# Completeness 94–97%, redundancy 0%, millions of reads — genomically perfect
# damage_model_p 0.70–0.79 — looked ancient under the old metric
# CtoT-0 ~0.037–0.042 — at background, no real deamination signal
# All Marine or early Transient — youngest sediments in your core

# ============================================================
# Damage plot: 3 panels by environment, 
#           one line per MAG, coloured by MAG
# ============================================================
# ── 1. Prep decay data for final 23 MAGs only ──────────────

final_hc_bins <- mag_ctot_hc$bin_first
ctot_cols     <- paste0("CtoT-", 0:12)

decay_23 <- pd_hc %>%
  filter(bin_first %in% final_hc_bins) %>%
  select(bin_first, reference, nb_reads_aligned, all_of(ctot_cols)) %>%
  pivot_longer(
    cols      = all_of(ctot_cols),
    names_to  = "pos_str",
    values_to = "freq"
  ) %>%
  mutate(position = as.integer(str_remove(pos_str, "CtoT-")) + 1L) %>%
  left_join(
    snap$mag_full %>% select(bin, short, EnvironmentCombined),
    by = c("bin_first" = "bin")
  ) %>%
  mutate(environment = factor(EnvironmentCombined, levels = env_order))

# ── 2. Per-MAG median per position ─────────────────────────
# (median across contigs within the MAG at each position)

decay_mag <- decay_23 %>%
  group_by(short, environment, position) %>%
  summarise(
    med = median(freq, na.rm = TRUE),
    q25 = quantile(freq, 0.25, na.rm = TRUE),
    q75 = quantile(freq, 0.75, na.rm = TRUE),
    .groups = "drop"
  )

# write_csv(decay_mag, file.path(out_tab, "decay_mag_MAG_final_23_QC.csv"))

# Check counts per environment
cat("MAGs per environment:\n")
print(decay_mag %>% 
        distinct(short, environment) %>% 
        count(environment))



make_pal <- function(env, n) {
  if (env == "Marine")     colorRampPalette(c("#FFAAAA", "#8B0000"))(n)
  else if (env == "Transient")  colorRampPalette(c("#C8C8C8", "#2F2F2F"))(n)
  else                          colorRampPalette(c("#AACFFF", "#003580"))(n)
}

mag_colours <- decay_mag %>%
  distinct(short, environment) %>%
  arrange(environment, short) %>%
  group_by(environment) %>%
  mutate(
    colour = make_pal(first(as.character(environment)), n())
  ) %>%
  ungroup()

cat("\nColours assigned:\n")
print(mag_colours)

decay_mag <- decay_mag %>%
  left_join(mag_colours, by = c("short", "environment"))

# ── 4. Build the 3-panel plot ───────────────────────────────

env_labels <- c(
  Marine     = "Marine  (n = 3)",
  Transient  = "Transient  (n = 16)",
  Freshwater = "Freshwater  (n = 4)"
)

# One function → one panel
make_panel <- function(env_name, show_y = TRUE) {
  
  d <- decay_mag %>% filter(environment == env_name)
  pal <- setNames(d$colour, d$short)
  
  p <- ggplot(d, aes(x = position, y = med,
                     colour = short, group = short)) +
    # IQR ribbon per MAG
    geom_ribbon(aes(ymin = q25, ymax = q75, fill = short),
                alpha = 0.12, colour = NA) +
    # Median line
    geom_line(linewidth = 0.85) +
    # Background line
    geom_hline(yintercept = 0.05, linetype = "dashed",
               colour = "grey40", linewidth = 0.4) +
    scale_colour_manual(values = pal, name = NULL) +
    scale_fill_manual(values   = pal, name = NULL,
                      guide    = "none") +
    scale_y_continuous(
      labels = scales::percent_format(accuracy = 1),
      limits = c(0, 0.36),
      expand = c(0, 0)
    ) +
    scale_x_continuous(breaks = c(1, 5, 10, 13),
                       limits = c(1, 13)) +
    labs(
      title = env_labels[env_name],
      x     = "Position from 5′ read end (bp)",
      y     = if (show_y) "C→T frequency (median ± IQR)" else NULL
    ) +
    theme_bw(base_size = 11) +
    theme(
      panel.grid       = element_blank(),
      plot.title       = element_text(size = 11, face = "bold",
                                      colour = cols_env[env_name]),
      legend.position  = "right",
      legend.text      = element_text(size = 7),
      legend.key.height = unit(0.5, "cm"),
      axis.title.y     = if (show_y) element_text() else element_blank()
    )
  p
}

pMar  <- make_panel("Marine",     show_y = TRUE)
pTran <- make_panel("Transient",  show_y = FALSE)
pFW   <- make_panel("Freshwater", show_y = FALSE)

# ── 5. Combine with patchwork ───────────────────────────────
fig_damage <- pMar + pTran + pFW +
  plot_layout(ncol = 3, widths = c(1, 1, 1)) +
  plot_annotation(
    title    = "5′ C→T deamination decay — 23 authenticated HC MAGs",
    subtitle = "Dashed line = expected background (~5%); ribbon = IQR across contigs",
    theme    = theme(
      plot.title    = element_text(size = 13, face = "bold"),
      plot.subtitle = element_text(size = 9, colour = "grey40")
    )
  )
ggsave(file.path(out_fig, "fig_damage_3panel_by_env.pdf"),
       fig_damage, width = 15, height = 3)
ggsave(file.path(out_fig, "fig_damage_3panel_by_env.svg"),
       fig_damage, width = 15, height = 3)

# ============================================================
# Final HC MAG set: bacterial/archaeal split
# ============================================================

final_hc_bins <- mag_ctot_hc$bin_first

snap$mag_full %>%
  filter(bin %in% final_hc_bins) %>%
  select(bin, short, EnvironmentCombined,
         domain = any_of(c("domain", "Domain",
                           "classification", "gtdb_taxonomy"))) %>%
  print(n = 23)

# writeLines(final_hc_bins,
#            file.path(out_tab, "HC_bin_names_ctot0_final.txt"))

mag_ctot_hc %>%
  select(MAG          = short,
         Environment  = environment,
         Completeness = SCG_completeness,
         Redundancy   = SCG_redundancy,
         N_contigs    = n_contigs,
         Total_reads  = total_reads_mag,
         CtoT0_mean   = ctot0_mean,
         CtoT0_sd     = ctot0_sd,
         bin          = bin_first) %>%
  mutate(across(where(is.numeric), ~ round(.x, 3))) %>%
  arrange(Environment, desc(CtoT0_mean)) %>%
# write_csv(file.path(out_tab, "HC_MAG_final_23_QC.csv"))

# ============================================================
# Ensure mag_ctot carries total_reads_mag + Site
#            (needed by S7B in the supplementary script)
# ============================================================

mag_ctot <- mag_ctot %>%
  left_join(
    snap$ancient_hq %>% select(bin, total_reads_mag, Site),
    by = c("bin_first" = "bin")
  )

# ============================================================
# Compute CtoT-0 for all 49 bins, enrich mag_full,
#           save snapshot
# ============================================================

mag_ctot_all <- pd_filt %>%
  group_by(bin_first) %>%
  summarise(
    ctot0_mean   = weighted.mean(`CtoT-0`, nb_reads_aligned, na.rm = TRUE),
    ctot0_sd     = wsd(`CtoT-0`, nb_reads_aligned),
    ctot0_median = median(`CtoT-0`, na.rm = TRUE),
    n_contigs    = n_distinct(reference),
    .groups      = "drop"
  )

cat("mag_ctot_all bins:", nrow(mag_ctot_all), "— expected 49\n")

# Enrich mag_full — store the updated version for the snapshot
mag_full_updated <- snap$mag_full %>%
  left_join(
    mag_ctot_all %>% select(bin_first, ctot0_mean, ctot0_sd, ctot0_median),
    by = c("bin" = "bin_first")
  )

cat("mag_full rows with ctot0_mean:",
    sum(!is.na(mag_full_updated$ctot0_mean)), "\n")

# Verify Site is present on mag_full_updated (needed by S4A/S4C)
stopifnot("Site" %in% names(mag_full_updated))

# Build snapshot — use mag_full_updated, not snap$mag_full
snap_updated <- c(
  snap[setdiff(names(snap), "mag_full")],   # drop old mag_full
  list(
    mag_full         = mag_full_updated,     # enriched mag_full  ← KEY FIX
    pd_binned        = pd_binned,
    pd_filt          = pd_filt,
    pd_hc            = pd_hc,
    mag_ctot_all     = mag_ctot_all,
    mag_ctot         = mag_ctot,             # 26 bins + total_reads_mag + Site
    mag_ctot_hc      = mag_ctot_hc,          # 23 bins
    hc_table         = hc_table,
    decay_mag        = decay_mag,
    mag_colours      = mag_colours,
    final_hc_bins    = final_hc_bins
  )
)

# saveRDS(snap_updated,
#         file.path(out_rds, "MAG_authentication_snapshot.rds"))
