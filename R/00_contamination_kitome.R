# =============================================================================
# PROKARYOTIC GENUS TABLE CLEANUP FOR ANCIENT SHOTGUN SEDADNA
# =============================================================================

suppressPackageStartupMessages({
  library(readxl)
  library(dplyr)
  library(tidyr)
  library(stringr)
  library(purrr)
  library(readr)
  library(ggplot2)
  library(ggrepel)
  library(scales)
  library(cowplot)
})

# -----------------------------------------------------------------------------
# PATHS
# -----------------------------------------------------------------------------
base_dir <- normalizePath("~/Documents/UiO/Stickelbacks", mustWork = TRUE)
out_fig  <- "/Users/tubartol/Documents/UiO/Stickelbacks/manuscript_final/figures" 
out_tab  <- "/Users/tubartol/Documents/UiO/Stickelbacks/manuscript_final/tabels"
out_rds_df  <- "/Users/tubartol/Documents/UiO/Stickelbacks/manuscript_final/dataframes"
snap_dir <- "/Users/tubartol/Documents/UiO/Stickelbacks/manuscript_final/snapshots"

KITOME_XLSX <- file.path(base_dir, "manuscript_final/my_tabels/Kitome_data.xlsx")

env_order <- c("Marine", "Transient", "Freshwater")
meta_cols <- c("sample", "Site_clean", "EnvironmentCombined",
               "depth_mid_cm", "bottom_cm", "top_cm", "Age_kyrBP_est")

# -----------------------------------------------------------------------------
# PARAMETERS
# -----------------------------------------------------------------------------
low_read_threshold <- 20000

# Ecological filters
eco_global_min_global_abund    <- 1e-5   # 0.001%
eco_global_min_prevalence      <- 0.05   # >= 5% of all samples
eco_global_min_relAb_in_sample <- 0

eco_env_min_global_abund       <- 1e-5   # 0.001% within env
eco_env_min_prevalence         <- 0.10   # >= 10% within that environment
eco_env_min_relAb_in_sample    <- 0

# -----------------------------------------------------------------------------
# INPUTS
# -----------------------------------------------------------------------------
genus_long_nr <- readRDS(file.path(base_dir, "manuscript_final/dataframes/2619_genus_long_nr.rds"
))
meta_clean <- read.csv(file.path(base_dir, "manuscript_final/my_tabels/meta_clean.csv"))

stopifnot(all(c("sample", "EnvironmentCombined", "Site_clean") %in% names(meta_clean)))
stopifnot(all(c("sample", "domain", "taxon", "reads") %in% names(genus_long_nr)))

# -----------------------------------------------------------------------------
# 1) BASE TABLE WITH CLEAN METADATA
# -----------------------------------------------------------------------------
meta_use <- meta_clean %>%
  select(any_of(meta_cols)) %>%
  distinct()

# Remove metadata columns already present to avoid .x/.y conflicts
genus_long_nr <- genus_long_nr %>%
  select(-any_of(setdiff(meta_cols, "sample"))) %>%
  left_join(meta_use, by = "sample") %>%
  filter(!is.na(EnvironmentCombined), EnvironmentCombined %in% env_order)

stopifnot(nrow(genus_long_nr) > 0)

# -----------------------------------------------------------------------------
# 2) PROK-ONLY BASE + LOW-READ SAMPLE FILTER
# -----------------------------------------------------------------------------
prok_genus_base <- genus_long_nr %>%
  filter(domain %in% c("Bacteria", "Archaea")) %>%
  group_by(sample) %>%
  mutate(total_prok_reads = sum(reads, na.rm = TRUE)) %>%
  ungroup()

low_read_samples <- prok_genus_base %>%
  distinct(sample, total_prok_reads, Site_clean, EnvironmentCombined, depth_mid_cm) %>%
  filter(total_prok_reads < low_read_threshold) %>%
  arrange(total_prok_reads)

write_tsv(low_read_samples,
          file.path(out_tab, "Table_low_read_samples_prok_genus.tsv"))

prok_genus_base <- prok_genus_base %>%
  filter(!sample %in% low_read_samples$sample) %>%
  group_by(sample) %>%
  mutate(
    total_prok_reads = sum(reads, na.rm = TRUE),
    relAb            = reads / total_prok_reads
  ) %>%
  ungroup()

stopifnot(nrow(prok_genus_base) > 0)
stopifnot(all(is.finite(prok_genus_base$relAb)))

# -----------------------------------------------------------------------------
# 3) KITOME PARSING
# -----------------------------------------------------------------------------
kit_raw <- readxl::read_excel(KITOME_XLSX, sheet = 1) %>%
  rename_with(str_trim)

stopifnot("Species" %in% names(kit_raw))

kitome_genera_ref <- kit_raw %>%
  pull(Species) %>%
  str_trim() %>%
  map(function(sp) {
    primary <- str_extract(sp, "^[A-Za-z]+")
    synonym <- str_match(sp, "\\(([A-Za-z]+)\\)")[, 2]
    unique(na.omit(c(primary, synonym)))
  }) %>%
  unlist() %>%
  unique() %>%
  sort()

definite_contaminants <- c(
  "Staphylococcus", "Corynebacterium", "Cutibacterium",
  "Propionibacterium", "Micrococcus", "Streptococcus"
)

your_genera  <- sort(unique(prok_genus_base$taxon))
kit_in_data  <- intersect(kitome_genera_ref, your_genera)
kit_not_found <- setdiff(kitome_genera_ref, your_genera)

write_lines(sort(kit_not_found),
            file.path(out_tab, "kitome_genera_not_found_in_dataset.txt"))

# -----------------------------------------------------------------------------
# 4) KITOME KW SCREENING
#    Tests whether each kitome genus shows environmental or site structure.
#    Contaminants should have no coherent structure; ecologically real genera
#    should vary with environment and/or depth, not just batch/site.
# -----------------------------------------------------------------------------
safe_kw <- function(vals, grps) {
  grps  <- as.character(grps)
  valid <- !is.na(vals) & !is.na(grps)
  tab   <- table(grps[valid])
  if (sum(tab > 0) < 2 || sum(valid) < 3) return(NA_real_)
  kruskal.test(vals[valid] ~ grps[valid])$p.value
}

safe_spearman <- function(vals, x) {
  ok <- is.finite(vals) & is.finite(x)
  if (sum(ok) < 3) return(NA_real_)
  suppressWarnings(cor(vals[ok], x[ok], method = "spearman"))
}

fmt_p <- function(x) {
  case_when(
    is.na(x)  ~ "NA",
    x < 0.001 ~ "<0.001",
    TRUE      ~ as.character(round(x, 3))
  )
}

kitome_kw <- kit_in_data %>%
  set_names() %>%
  map_dfr(function(g) {
    d <- prok_genus_base %>% filter(taxon == g)
    
    env_medians <- d %>%
      group_by(EnvironmentCombined) %>%
      summarise(
        med = round(median(relAb * 100, na.rm = TRUE), 5),
        .groups = "drop"
      ) %>%
      pivot_wider(names_from  = EnvironmentCombined,
                  values_from = med,
                  names_prefix = "med_pct_")
    
    tibble(
      taxon            = g,
      literature_class = if_else(g %in% definite_contaminants,
                                 "definite_contaminant", "putative_contaminant"),
      n_samples        = n_distinct(d$sample),
      n_nonzero        = sum(d$relAb > 0, na.rm = TRUE),
      prev_pct         = round(100 * mean(d$relAb > 0, na.rm = TRUE), 1),
      mean_relAb_pct   = round(mean(d$relAb  * 100, na.rm = TRUE), 6),
      median_relAb_pct = round(median(d$relAb * 100, na.rm = TRUE), 6),
      max_relAb_pct    = round(max(d$relAb   * 100, na.rm = TRUE), 5),
      p_KW_environment = safe_kw(d$relAb, d$EnvironmentCombined),
      p_KW_site        = safe_kw(d$relAb, d$Site_clean),
      rho_depth        = safe_spearman(d$relAb, d$depth_mid_cm)
    ) %>%
      bind_cols(env_medians)
  }) %>%
  mutate(
    sig_env    = !is.na(p_KW_environment) & p_KW_environment < 0.05,
    sig_site   = !is.na(p_KW_site)        & p_KW_site        < 0.05,
    sig_either = sig_env | sig_site,
    # Diagnose pattern: env-only → plausibly ecological; site-only → batch artefact
    structure_pattern = case_when(
      sig_env  & !sig_site ~ "env_only",
      sig_env  &  sig_site ~ "env_and_site",
      !sig_env &  sig_site ~ "site_only",
      TRUE                 ~ "no_structure"
    ),
    decision = case_when(
      literature_class == "definite_contaminant"                  ~ "exclude_definite",
      literature_class == "putative_contaminant" & sig_env        ~ "flag_retain",
      literature_class == "putative_contaminant"                  ~ "exclude_putative",
      TRUE                                                        ~ "exclude_putative"
    ),
    p_KW_environment_fmt = fmt_p(p_KW_environment),
    p_KW_site_fmt        = fmt_p(p_KW_site)
  ) %>%
  left_join(
    kit_raw %>%
      mutate(taxon = str_extract(str_trim(Species), "^[A-Za-z]+")) %>%
      select(taxon, Source, References) %>%
      distinct(taxon, .keep_all = TRUE),
    by = "taxon"
  )

# -----------------------------------------------------------------------------
# 5) BIOLOGICAL PLAUSIBILITY OVERRIDES
#    override_reagent : canonical lab/skin contaminants that show env or site
#                       structure only due to batch covariation with env.
#    override_batch   : genera with sig_either TRUE but pattern is site-only
#                       or env+site, consistent with batch/extraction confound.
#    All overrides are applied AFTER the KW screening to be transparent.
# -----------------------------------------------------------------------------
override_reagent <- c("Ralstonia")

override_batch <- c(
  "Bradyrhizobium",
  "Pseudomonas",
  "Methylobacterium",
  "Bacillus",
  "Enterobacter"
)

all_overrides <- c(override_reagent, override_batch)

# Sanity check: overrides must all be in flag_retain (otherwise override is moot)
not_flagged <- setdiff(
  all_overrides,
  kitome_kw %>% filter(decision == "flag_retain") %>% pull(taxon)
)

kitome_kw <- kitome_kw %>%
  mutate(
    override_reason = case_when(
      taxon %in% override_reagent ~
        "override_reagent: canonical reagent contaminant; env structure likely batch covariation",
      taxon %in% override_batch ~
        "override_batch: site-only or env+site signal consistent with extraction batch confound",
      TRUE ~ NA_character_
    ),
    decision = if_else(taxon %in% all_overrides, "exclude_putative", decision),
    decision_label = case_when(
      decision == "exclude_definite" ~ "Excluded (definite contaminant)",
      decision == "exclude_putative" & !is.na(override_reason) ~ "Excluded (override: batch/reagent)",
      decision == "exclude_putative" ~ "Excluded (no env. structure)",
      decision == "flag_retain"      ~ "Flagged — retained",
      TRUE                           ~ "Unknown"
    )
  )

exclude_kitome <- kitome_kw %>%
  filter(str_starts(decision, "exclude")) %>%
  pull(taxon)

flag_kitome <- kitome_kw %>%
  filter(decision == "flag_retain") %>%
  pull(taxon)

# -----------------------------------------------------------------------------
# 6) CONTAMINATION-FLAGGED AND CONTAMINATION-CLEAN TABLES
# -----------------------------------------------------------------------------
prok_genus_FINAL_long <- prok_genus_base %>%
  mutate(
    kitome_flag = case_when(
      taxon %in% (kitome_kw %>%
                    filter(decision == "exclude_definite") %>% pull(taxon))
      ~ "kitome_exclude_definite",
      taxon %in% (kitome_kw %>%
                    filter(decision == "exclude_putative") %>% pull(taxon))
      ~ "kitome_exclude_putative",
      taxon %in% flag_kitome ~ "kitome_flag_retain",
      TRUE                   ~ "not_kitome"
    )
  )

prok_genus_CLEAN_long <- prok_genus_FINAL_long %>%
  filter(!taxon %in% exclude_kitome) %>%
  group_by(sample) %>%
  mutate(
    total_prok_reads_clean = sum(reads, na.rm = TRUE),
    relAb_clean            = reads / total_prok_reads_clean
  ) %>%
  ungroup()

check_sums_clean <- prok_genus_CLEAN_long %>%
  group_by(sample) %>%
  summarise(s = sum(relAb_clean), .groups = "drop")

stopifnot(all(abs(check_sums_clean$s - 1) < 1e-6))

# -----------------------------------------------------------------------------
# 7) WIDE TABLE HELPER
# -----------------------------------------------------------------------------
make_wide <- function(long_df, value_col, meta_df = meta_use) {
  long_df %>%
    select(sample, taxon, all_of(value_col)) %>%
    pivot_wider(
      names_from  = taxon,
      values_from = all_of(value_col),
      values_fill = 0
    ) %>%
    left_join(meta_df, by = "sample") %>%
    relocate(any_of(meta_cols))
}

prok_genus_FINAL_wide_abs   <- make_wide(prok_genus_FINAL_long, "reads")
prok_genus_FINAL_wide_relAb <- make_wide(prok_genus_FINAL_long, "relAb")
prok_genus_CLEAN_wide_abs   <- make_wide(prok_genus_CLEAN_long, "reads")
prok_genus_CLEAN_wide_relAb <- make_wide(prok_genus_CLEAN_long, "relAb_clean")

# -----------------------------------------------------------------------------
# 8) ECOLOGICAL FILTERING FUNCTIONS
#    Uses .data[[relab_col]] inside summarise() to avoid fragile rename() calls.
# -----------------------------------------------------------------------------
filter_ecological_global <- function(df,
                                     relab_col = "relAb_clean",
                                     min_global_abund    = 1e-5,
                                     min_prevalence      = 0.05,
                                     min_relAb_in_sample = 0) {
  stopifnot(all(c("sample", "taxon", "reads") %in% names(df)))
  stopifnot(relab_col %in% names(df))
  
  df0 <- df %>%
    select(any_of(c(meta_cols, "sample", "taxon", "reads", relab_col))) %>%
    group_by(sample, taxon) %>%
    summarise(
      reads     = sum(reads, na.rm = TRUE),
      relAb_use = sum(.data[[relab_col]], na.rm = TRUE),
      across(any_of(setdiff(meta_cols, "sample")), \(x) x[1]),
      .groups = "drop"
    )
  
  total_reads_all <- sum(df0$reads, na.rm = TRUE)
  
  tax_summ <- df0 %>%
    group_by(taxon) %>%
    summarise(
      tax_reads    = sum(reads, na.rm = TRUE),
      global_abund = tax_reads / total_reads_all,
      prevalence   = mean(relAb_use > min_relAb_in_sample, na.rm = TRUE),
      keep         = global_abund >= min_global_abund & prevalence >= min_prevalence,
      .groups = "drop"
    ) %>%
    arrange(desc(keep), desc(global_abund), desc(prevalence))
  
  df_keep <- df0 %>%
    left_join(tax_summ, by = "taxon") %>%
    filter(keep)
  
  list(df_keep = df_keep, tax_summ = tax_summ)
}

filter_ecological_within_env <- function(df,
                                         relab_col = "relAb_clean",
                                         min_global_abund    = 1e-5,
                                         min_prevalence      = 0.10,
                                         min_relAb_in_sample = 0) {
  stopifnot(all(c("sample", "taxon", "reads", "EnvironmentCombined") %in% names(df)))
  stopifnot(relab_col %in% names(df))
  
  df0 <- df %>%
    select(any_of(c(meta_cols, "sample", "taxon", "reads", relab_col))) %>%
    group_by(sample, taxon, EnvironmentCombined) %>%
    summarise(
      reads     = sum(reads, na.rm = TRUE),
      relAb_use = sum(.data[[relab_col]], na.rm = TRUE),
      across(any_of(setdiff(meta_cols, c("sample", "EnvironmentCombined"))), \(x) x[1]),
      .groups = "drop"
    )
  
  tax_env_summ <- df0 %>%
    group_by(EnvironmentCombined) %>%
    mutate(total_reads_env = sum(reads, na.rm = TRUE)) %>%
    ungroup() %>%
    group_by(EnvironmentCombined, taxon) %>%
    summarise(
      tax_reads_env    = sum(reads, na.rm = TRUE),
      total_reads_env  = unique(total_reads_env),
      global_abund_env = tax_reads_env / total_reads_env,
      prevalence_env   = mean(relAb_use > min_relAb_in_sample, na.rm = TRUE),
      keep_env         = global_abund_env >= min_global_abund &
        prevalence_env >= min_prevalence,
      .groups = "drop"
    )
  
  tax_keep <- tax_env_summ %>%
    group_by(taxon) %>%
    summarise(
      keep_any_env         = any(keep_env),
      n_env_pass           = sum(keep_env),
      pass_envs            = paste(EnvironmentCombined[keep_env], collapse = ";"),
      max_global_abund_env = max(global_abund_env, na.rm = TRUE),
      max_prevalence_env   = max(prevalence_env, na.rm = TRUE),
      .groups = "drop"
    )
  
  df_keep <- df0 %>%
    left_join(tax_keep, by = "taxon") %>%
    filter(keep_any_env)
  
  list(df_keep = df_keep, tax_summ = tax_keep, tax_env_summ = tax_env_summ)
}
# -----------------------------------------------------------------------------
# 9) ECOLOGICAL FILTERS — MAIN ANALYSES
# -----------------------------------------------------------------------------
res_prok_genus_ECO_GLOBAL <- filter_ecological_global(
  prok_genus_CLEAN_long,
  relab_col           = "relAb_clean",
  min_global_abund    = eco_global_min_global_abund,
  min_prevalence      = eco_global_min_prevalence,
  min_relAb_in_sample = eco_global_min_relAb_in_sample
)

prok_genus_ECO_GLOBAL_long     <- res_prok_genus_ECO_GLOBAL$df_keep
prok_genus_ECO_GLOBAL_tax_summ <- res_prok_genus_ECO_GLOBAL$tax_summ

prok_genus_ECO_GLOBAL_wide_abs   <- make_wide(prok_genus_ECO_GLOBAL_long, "reads")
prok_genus_ECO_GLOBAL_wide_relAb <- make_wide(prok_genus_ECO_GLOBAL_long, "relAb_use")

res_prok_genus_ECO_WITHIN_ENV <- filter_ecological_within_env(
  prok_genus_CLEAN_long,
  relab_col           = "relAb_clean",
  min_global_abund    = eco_env_min_global_abund,
  min_prevalence      = eco_env_min_prevalence,
  min_relAb_in_sample = eco_env_min_relAb_in_sample
)

prok_genus_ECO_WITHIN_ENV_long         <- res_prok_genus_ECO_WITHIN_ENV$df_keep
prok_genus_ECO_WITHIN_ENV_tax_summ     <- res_prok_genus_ECO_WITHIN_ENV$tax_summ
prok_genus_ECO_WITHIN_ENV_tax_env_summ <- res_prok_genus_ECO_WITHIN_ENV$tax_env_summ

prok_genus_ECO_WITHIN_ENV_wide_abs   <- make_wide(prok_genus_ECO_WITHIN_ENV_long, "reads")
prok_genus_ECO_WITHIN_ENV_wide_relAb <- make_wide(prok_genus_ECO_WITHIN_ENV_long, "relAb_use")

# -----------------------------------------------------------------------------
# 9b) STRICT ECOLOGICAL FILTER — DIAGNOSTIC ONLY
#     DO NOT USE FOR MAIN ECOLOGY ANALYSES.
#     Use as a sensitivity check to verify primary results are not driven by
#     rare/low-abundance genera.
# -----------------------------------------------------------------------------
res_prok_genus_ECO_STRICT <- filter_ecological_global(
  prok_genus_CLEAN_long,
  relab_col           = "relAb_clean",
  min_global_abund    = 1e-3,   # 0.1% global abundance
  min_prevalence      = 0.20,   # >= 20% of samples
  min_relAb_in_sample = 1e-4
)

prok_genus_ECO_STRICT_long     <- res_prok_genus_ECO_STRICT$df_keep
prok_genus_ECO_STRICT_tax_summ <- res_prok_genus_ECO_STRICT$tax_summ

strict_summary <- prok_genus_ECO_STRICT_tax_summ %>%
  summarise(total = n(), kept = sum(keep), dropped = sum(!keep))
print(strict_summary)

prok_genus_ECO_STRICT_wide_abs   <- make_wide(prok_genus_ECO_STRICT_long, "reads")
prok_genus_ECO_STRICT_wide_relAb <- make_wide(prok_genus_ECO_STRICT_long, "relAb_use")

# -----------------------------------------------------------------------------
# 10) TABLES
# -----------------------------------------------------------------------------
supp_table_kitome <- kitome_kw %>%
  mutate(across(starts_with("med_pct_"), ~ replace_na(., 0))) %>%
  dplyr::select(
    taxon, literature_class, n_samples, n_nonzero, prev_pct,
    mean_relAb_pct, median_relAb_pct, max_relAb_pct,
    starts_with("med_pct_"),
    p_KW_environment_fmt, p_KW_site_fmt, rho_depth,
    sig_env, sig_site, sig_either, structure_pattern,
    decision, decision_label, override_reason, Source, References
  ) %>%
  dplyr::rename(
    Genus                    = taxon,
    Literature_class         = literature_class,
    N_samples                = n_samples,
    N_nonzero_samples        = n_nonzero,
    Prevalence_pct           = prev_pct,
    Mean_relAb_pct           = mean_relAb_pct,
    Median_relAb_pct         = median_relAb_pct,
    Max_relAb_pct            = max_relAb_pct,
    KW_p_EnvironmentCombined = p_KW_environment_fmt,
    KW_p_Site                = p_KW_site_fmt,
    Spearman_rho_depth       = rho_depth,
    Sig_by_Environment       = sig_env,
    Sig_by_Site              = sig_site,
    Sig_by_either            = sig_either,
    Structure_pattern        = structure_pattern,
    Decision                 = decision,
    Decision_label           = decision_label,
    Override_reason          = override_reason,
    Kitome_source            = Source,
    Kitome_references        = References
  ) %>%
  dplyr::arrange(Decision, Genus)

write_csv(supp_table_kitome,
          file.path(out_tab, "TableS_kitome_screening_decisions.csv"))

write_tsv(prok_genus_ECO_GLOBAL_tax_summ,
          file.path(out_tab, "Table_prok_genus_ECO_GLOBAL_tax_summ.tsv"))

write_tsv(prok_genus_ECO_WITHIN_ENV_tax_summ,
          file.path(out_tab, "Table_prok_genus_ECO_WITHIN_ENV_tax_summ.tsv"))

write_tsv(prok_genus_ECO_WITHIN_ENV_tax_env_summ,
          file.path(out_tab, "Table_prok_genus_ECO_WITHIN_ENV_tax_env_summ.tsv"))

write_tsv(prok_genus_ECO_STRICT_tax_summ,
          file.path(out_tab, "Table_prok_genus_ECO_STRICT_tax_summ.tsv"))

# -----------------------------------------------------------------------------
# 11) FIGURES
# -----------------------------------------------------------------------------

# --- 11a) Kitome decision dot plot -------------------------------------------
dec_cols <- c(
  "Excluded (definite contaminant)"    = "#CC3333",
  "Excluded (no env. structure)"       = "#F4A582",
  "Excluded (override: batch/reagent)" = "#E08040",
  "Flagged — retained"                 = "#4682B4"
)

plot_df_dot <- kitome_kw %>%
  mutate(
    mean_relAb_pct = pmax(mean_relAb_pct, 1e-5),
    decision_label = factor(decision_label, levels = names(dec_cols))
  )

p_dot <- ggplot(plot_df_dot,
                aes(x     = mean_relAb_pct,
                    y     = p_KW_environment,
                    colour = decision_label,
                    size   = max_relAb_pct,
                    label  = taxon)) +
  geom_hline(yintercept = 0.05, linetype = "dashed",
             colour = "grey50", linewidth = 0.4) +
  geom_point(alpha = 0.85) +
  geom_text_repel(size          = 2.8,
                  fontface      = "italic",
                  max.overlaps  = 25,
                  segment.size  = 0.25,
                  segment.colour = "grey60",
                  box.padding   = 0.4) +
  scale_x_log10(
    labels = label_percent(scale = 1, accuracy = 0.001),
    breaks = 10^seq(-4, 1, 1)
  ) +
  scale_y_continuous(
    limits = c(0, 1.02),
    breaks = c(0, 0.05, 0.25, 0.5, 0.75, 1)
  ) +
  scale_colour_manual(values = dec_cols, name = NULL) +
  scale_size_continuous(name = "Max relAb (%)", range = c(2, 7)) +
  labs(
    x     = "Mean relative abundance (%)",
    y     = "Kruskal-Wallis p (EnvironmentCombined)",
    title = "Kitome genera: abundance versus environmental structure"
  ) +
  theme_bw(base_size = 11) +
  theme(
    legend.position  = "right",
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(colour = "grey92")
  )

ggsave(file.path(out_fig, "FigS_kitome_dotplot.png"),
       p_dot, width = 7, height = 5, dpi = 300)
ggsave(file.path(out_fig, "FigS_kitome_dotplot.svg"),
       p_dot, width = 7, height = 5)

# --- 11b) Per-sample prokaryotic read depth ----------------------------------
df_reads <- prok_genus_base %>%
  distinct(sample, total_prok_reads, Site_clean, EnvironmentCombined, depth_mid_cm)

p_reads <- ggplot(df_reads,
                  aes(x    = reorder(sample, total_prok_reads),
                      y    = total_prok_reads,
                      fill = EnvironmentCombined)) +
  geom_col() +
  geom_hline(yintercept = low_read_threshold,
             linetype = "dashed", colour = "red") +
  coord_flip() +
  scale_fill_manual(
    values = c(Marine = "#CD5C5C", Transient = "#71797E", Freshwater = "#4682B4")
  ) +
  labs(x = "Sample", y = "Total prok reads",
       title = "Per-sample prokaryotic read depth") +
  theme_bw(base_size = 11)

ggsave(file.path(out_fig, "FigS_prok_read_depth.png"),
       p_reads, width = 7, height = 8, dpi = 300)

# --- 11c) Pseudomonas depth check (example) ----------------------------------
if ("Pseudomonas" %in% unique(prok_genus_FINAL_long$taxon)) {
  p_pseudo <- prok_genus_FINAL_long %>%
    filter(taxon == "Pseudomonas") %>%
    ggplot(aes(x = depth_mid_cm, y = relAb, colour = EnvironmentCombined)) +
    geom_point(size = 3) +
    facet_wrap(~ Site_clean, scales = "free_x") +
    scale_colour_manual(
      values = c(Marine = "#CD5C5C", Transient = "#71797E", Freshwater = "#4682B4")
    ) +
    theme_bw(base_size = 11) +
    labs(title = "Pseudomonas relAb vs depth",
         x = "Depth (cm)", y = "Relative abundance")
  
  ggsave(file.path(out_fig, "FigS_Pseudomonas_depth_check.png"),
         p_pseudo, width = 8, height = 4, dpi = 300)
}

# --- 11d) FILTERING OVERVIEW FIGURE (main figure) ----------------------------
# Summarises genus and sample counts after each filtering step.
# This is the first quantitative figure for the prokaryotic analysis chapter.
filter_summary <- tibble(
  step = factor(c(
    "Base\n(prok, low-read filtered)",
    "Kitome-clean",
    "ECO within-env\n(recommended)",
    "ECO strict\n(diagnostic)"
  ), levels = c(
    "Base\n(prok, low-read filtered)",
    "Kitome-clean",
    "ECO within-env\n(recommended)",
    "ECO strict\n(diagnostic)"
  )),
  n_samples = c(
    n_distinct(prok_genus_base$sample),
    n_distinct(prok_genus_CLEAN_long$sample),
    n_distinct(prok_genus_ECO_WITHIN_ENV_long$sample),
    n_distinct(prok_genus_ECO_STRICT_long$sample)
  ),
  n_genera = c(
    n_distinct(prok_genus_base$taxon),
    n_distinct(prok_genus_CLEAN_long$taxon),
    n_distinct(prok_genus_ECO_WITHIN_ENV_long$taxon),
    n_distinct(prok_genus_ECO_STRICT_long$taxon)
  )
)

# Panel A — samples retained
p_filt_s <- ggplot(filter_summary,
                   aes(x = step, y = n_samples, group = 1)) +
  geom_line(linewidth = 0.7, colour = "grey40") +
  geom_point(size = 3, colour = "#CD5C5C") +
  geom_text(aes(label = n_samples),
            vjust = -0.8, size = 3.2) +
  expand_limits(y = 0) +
  theme_bw(base_size = 11) +
  labs(x = NULL, y = "Samples retained",
       title = "A") +
  theme(axis.text.x = element_text(angle = 0, hjust = 0.5))

# Panel B — genera retained
p_filt_g <- ggplot(filter_summary,
                   aes(x = step, y = n_genera, group = 1)) +
  geom_line(linewidth = 0.7, colour = "grey40") +
  geom_point(size = 3, colour = "#4682B4") +
  geom_text(aes(label = n_genera),
            vjust = -0.8, size = 3.2) +
  expand_limits(y = 0) +
  theme_bw(base_size = 11) +
  labs(x = NULL, y = "Prokaryotic genera retained",
       title = "B") +
  theme(axis.text.x = element_text(angle = 0, hjust = 0.5))

fig_filter_overview <- cowplot::plot_grid(
  p_filt_s, p_filt_g,
  ncol  = 1,
  align = "v",
  rel_heights = c(1, 1)
)

ggsave(file.path(out_fig, "Fig1_filtering_overview.png"),
       fig_filter_overview, width = 7, height = 7, dpi = 300)
ggsave(file.path(out_fig, "Fig1_filtering_overview.svg"),
       fig_filter_overview, width = 7, height = 7)

# Also write the filter_summary table for methods reporting
write_tsv(filter_summary,
          file.path(out_tab, "Table_filtering_overview_summary.tsv"))

# -----------------------------------------------------------------------------
# 12) SAVE OUTPUTS
# -----------------------------------------------------------------------------
saveRDS(prok_genus_FINAL_long,
        file.path(out_rds_df, "prok_genus_FINAL_long.rds"))
saveRDS(prok_genus_FINAL_wide_abs,
        file.path(out_rds_df, "prok_genus_FINAL_wide_abs.rds"))
saveRDS(prok_genus_FINAL_wide_relAb,
        file.path(out_rds_df, "prok_genus_FINAL_wide_relAb.rds"))

saveRDS(prok_genus_CLEAN_long,
        file.path(out_rds_df, "prok_genus_CLEAN_long.rds"))
saveRDS(prok_genus_CLEAN_wide_abs,
        file.path(out_rds_df, "prok_genus_CLEAN_wide_abs.rds"))
saveRDS(prok_genus_CLEAN_wide_relAb,
        file.path(out_rds_df, "prok_genus_CLEAN_wide_relAb.rds"))

saveRDS(prok_genus_ECO_GLOBAL_long,
        file.path(out_rds_df, "prok_genus_ECO_GLOBAL_long.rds"))
saveRDS(prok_genus_ECO_GLOBAL_wide_abs,
        file.path(out_rds_df, "prok_genus_ECO_GLOBAL_wide_abs.rds"))
saveRDS(prok_genus_ECO_GLOBAL_wide_relAb,
        file.path(out_rds_df, "prok_genus_ECO_GLOBAL_wide_relAb.rds"))
saveRDS(prok_genus_ECO_GLOBAL_tax_summ,
        file.path(out_rds_df, "prok_genus_ECO_GLOBAL_tax_summ.rds"))

saveRDS(prok_genus_ECO_WITHIN_ENV_long,
        file.path(out_rds_df, "prok_genus_ECO_WITHIN_ENV_long.rds"))
saveRDS(prok_genus_ECO_WITHIN_ENV_wide_abs,
        file.path(out_rds_df, "prok_genus_ECO_WITHIN_ENV_wide_abs.rds"))
saveRDS(prok_genus_ECO_WITHIN_ENV_wide_relAb,
        file.path(out_rds_df, "prok_genus_ECO_WITHIN_ENV_wide_relAb.rds"))
saveRDS(prok_genus_ECO_WITHIN_ENV_tax_summ,
        file.path(out_rds_df, "prok_genus_ECO_WITHIN_ENV_tax_summ.rds"))
saveRDS(prok_genus_ECO_WITHIN_ENV_tax_env_summ,
        file.path(out_rds_df, "prok_genus_ECO_WITHIN_ENV_tax_env_summ.rds"))

saveRDS(prok_genus_ECO_STRICT_long,
        file.path(out_rds_df, "prok_genus_ECO_STRICT_long.rds"))
saveRDS(prok_genus_ECO_STRICT_wide_abs,
        file.path(out_rds_df, "prok_genus_ECO_STRICT_wide_abs.rds"))
saveRDS(prok_genus_ECO_STRICT_wide_relAb,
        file.path(out_rds_df, "prok_genus_ECO_STRICT_wide_relAb.rds"))

write_tsv(prok_genus_FINAL_long,
          file.path(out_tab, "prok_genus_FINAL_long.tsv"))
write_tsv(prok_genus_CLEAN_long,
          file.path(out_tab, "prok_genus_CLEAN_long.tsv"))
write_tsv(prok_genus_ECO_GLOBAL_long,
          file.path(out_tab, "prok_genus_ECO_GLOBAL_long.tsv"))
write_tsv(prok_genus_ECO_WITHIN_ENV_long,
          file.path(out_tab, "prok_genus_ECO_WITHIN_ENV_long.tsv"))


# -----------------------------------------------------------------------------
# Figure 1B – filtering overview (next to basin cartoon)
# -----------------------------------------------------------------------------
# 1) Load manifest and flag horizons used in ecology
manifest    <- readRDS(file.path(snap_dir, "QC_session_snapshot.rds"))
qc_manifest <- manifest$qc_manifest

if (!exists("meta_mod")) {
  stop("meta_mod must be loaded before building Fig1B (metadata for ecology analyses).")
}

qc_manifest <- qc_manifest %>%
  mutate(in_ecology = sample %in% meta_mod$sample)

# 2) Horizons retained across QC, low-read, kitome, ECO
n_sequenced   <- nrow(qc_manifest)
n_qc_ok       <- qc_manifest %>% filter(!no_data) %>% nrow()
n_non_lowread <- qc_manifest %>% filter(!no_data, !low_read) %>% nrow()
n_kitome_samp <- n_distinct(prok_genus_CLEAN_long$sample)
n_eco_samp    <- n_distinct(prok_genus_ECO_WITHIN_ENV_long$sample)

funnel_df <- tibble(
  step = factor(c(
    "Sequenced\nhorizons",
    "Post-QC\n(non-NA)",
    "≥50k reads",
    "Kitome-clean\nprokaryotic table",
    "Within-env ECO\ncommunity matrix"
  ), levels = c(
    "Sequenced\nhorizons",
    "Post-QC\n(non-NA)",
    "≥50k reads",
    "Kitome-clean\nprokaryotic table",
    "Within-env ECO\ncommunity matrix"
  )),
  n = c(
    n_sequenced,
    n_qc_ok,
    n_non_lowread,
    n_kitome_samp,
    n_eco_samp
  )
)

p_funnel <- ggplot(funnel_df, aes(x = step, y = n, group = 1)) +
  geom_area(fill = "grey92", colour = NA, alpha = 0.3) +
  geom_line(colour = "black", linewidth = 0.6) +
  geom_point(size = 2.5, fill = "grey92", pch = 21) +
  geom_text(aes(label = n), vjust = -1.1, size = 3) +
  expand_limits(y = 0) +
  labs(
    tag = "B1",
    x   = NULL,
    y   = "Number of horizons",
    subtitle = "Retention across QC, low-read threshold, kitome filter, and ECO filter"
  ) +
  theme_bw(base_size = 12) +
  theme(
    panel.grid.minor = element_blank(),
    axis.text.x      = element_text(size = 12, angle = 45, hjust = 1),
    axis.text.y      = element_text(size = 12),
    axis.title       = element_text(size = 12),
    plot.subtitle    = element_text(size = 11)
  )

# 3) Genera retained across kitome + ECO + env-filter
n_base_total   <- n_distinct(prok_genus_base$taxon)
n_kitome_total <- n_distinct(prok_genus_CLEAN_long$taxon)
n_eco_total    <- n_distinct(prok_genus_ECO_WITHIN_ENV_long$taxon)


n_eco_env <- n_distinct(prok_genus_ECO_STRICT_long$taxon) # expected 158

genus_counts <- tibble(
  step = factor(c(
    "Base prokaryotic\ngenus table",
    "Kitome-clean\ngenus table",
    "Within-env ECO\n(all genera)",
    "Within-env ECO\n(env-filtered)"
  ), levels = c(
    "Base prokaryotic\ngenus table",
    "Kitome-clean\ngenus table",
    "Within-env ECO\n(all genera)",
    "Within-env ECO\n(env-filtered)"
  )),
  n_genera = c(
    n_base_total,
    n_kitome_total,
    n_eco_total,
    n_eco_env
  )
)

p_genera <- ggplot(genus_counts,
                   aes(x = step, y = n_genera, group = 1)) +
  geom_area(fill = "grey92", colour = NA, alpha = 0.3) +
  geom_line(colour = "black", linewidth = 0.6) +
  geom_point(size = 2.5, fill = "grey92", pch = 21) +
  geom_text(aes(label = n_genera), vjust = -1.1, size = 3) +
  expand_limits(y = 0) +
  labs(
    tag = "B2",
    x   = NULL,
    y   = "Prokaryotic genera",
    subtitle = "Total vs environment-filtered genus richness"
  ) +
  theme_bw(base_size = 12) +
  theme(
    panel.grid.minor = element_blank(),
    axis.text.x      = element_text(size = 12, angle = 45, hjust = 1),
    axis.text.y      = element_text(size = 12),
    axis.title       = element_text(size = 12),
    plot.subtitle    = element_text(size = 11)
  )

# 4) Combine panels and save
Fig1B <- cowplot::plot_grid(
  p_funnel,
  p_genera,
  ncol = 1,
  align = "v",
  rel_heights = c(1, 1)
)

ggsave(file.path(out_fig, "Fig1B_filtering_pipeline.png"),
       Fig1B, width = 4, height = 6.5, dpi = 300)
ggsave(file.path(out_fig, "Fig1B_filtering_pipeline.svg"),
       Fig1B, width = 4, height = 6.5)



kitome_long <- prok_genus_FINAL_long %>%   # adjust name if different
  semi_join(kitome_kw, by = "taxon") %>%
  left_join(
    kitome_kw %>%
      select(taxon, decision_label),
    by = "taxon"
  ) %>%
  mutate(
    relAb_pct = relAb * 100,
    relAb_pct = pmax(relAb_pct, 1e-4),  # avoid zeros on log scale
    decision_label = factor(decision_label, levels = names(dec_cols)),
    taxon = factor(taxon, levels = kitome_kw$taxon[order(kitome_kw$mean_relAb_pct)])
  )


p_kitome_samples <- ggplot(
  kitome_long,
  aes(x = log10(relAb_pct),
      y = taxon,
      fill = EnvironmentCombined)
) +
  geom_boxplot(
    position     = position_dodge(width = 0.7),
    outlier.shape = NA,
    alpha        = 0.6,
    linewidth    = 0.35
  ) +
  geom_jitter(
    aes(colour = EnvironmentCombined),
    position = position_jitterdodge(
      jitter.width  = 0.05,
      jitter.height = 0.2,
      dodge.width   = 0.7
    ),
    size   = 1.2,
    alpha  = 0.4,
    stroke = 0.1
  ) +
  scale_fill_manual(values = cols_env, name = "Environment") +
  scale_colour_manual(values = cols_env, guide = "none") +
  scale_x_continuous(
    name   = "log10(relative abundance % + 1e-4)",
    breaks = -4:2,
    labels = function(x) sprintf("1e%d", x)
  ) +
  labs(
    y     = NULL,
    title = "Kitome genera: per-sample abundance by environment"
  ) +
  theme_bw(base_size = 11) +
  theme(
    axis.text.y     = element_text(size = 7, face = "italic"),
    legend.position = "right",
    panel.grid.minor = element_blank()
  )

ggsave(file.path(out_fig, "FigS_kitome_per_sample.png"),
       p_kitome_samples, width = 7.5, height = 6, dpi = 300)
ggsave(file.path(out_fig, "FigS_kitome_per_sample.svg"),
       p_kitome_samples, width = 7.5, height = 6)



plot_df_bar <- kitome_kw %>%
  mutate(
    # Convert percents to fractions
    median_relAb = median_relAb_pct / 100,
    max_relAb    = max_relAb_pct    / 100,
    median_relAb = pmax(median_relAb, 1e-6),
    max_relAb    = pmax(max_relAb,  median_relAb),  # ensure max >= median
    # Order taxa by median abundance
    taxon = factor(
      taxon,
      levels = taxon[order(median_relAb)]
    ),
    decision_label = factor(decision_label, levels = names(dec_cols)),
    sig_env = p_KW_environment < 0.05  # or use your BH-adjusted flag if you have it
  )

p_kitome_summary <- ggplot(
  plot_df_bar,
  aes(y = taxon, fill = decision_label)
) +
  # Range segment: median -> max
  geom_segment(
    aes(x = median_relAb, xend = max_relAb,
        y = taxon,       yend = taxon),
    inherit.aes = FALSE,
    colour      = "grey50",
    linewidth   = 0.4
  ) +
  # Median bar
  geom_col(
    aes(x = median_relAb),
    width     = 0.7,
    colour    = "grey30",
    linewidth = 0.2
  ) +
  # KW environment significance marker at max
  geom_point(
    data = subset(plot_df_bar, sig_env),
    aes(x = max_relAb, y = taxon),
    inherit.aes = FALSE,
    shape  = 21,
    fill   = "black",
    size   = 1.9,
    stroke = 0
  ) +
  scale_fill_manual(values = dec_cols, name = NULL) +
  scale_x_continuous(
    limits = c(0, 0.05),
    breaks = c(0, 0.01, 0.02, 0.03, 0.04, 0.05),
    labels = scales::label_percent(accuracy = 1)
  )+
  labs(
    x     = "Median relative abundance across samples (%)",
    y     = NULL,
  ) +
  theme_bw(base_size = 11) +
  theme(
    axis.text.y      = element_text(size = 11, face = "italic"),
    axis.text.x      = element_text(size = 11),
    legend.position  = "right",
    panel.grid.minor = element_blank()
  )

ggsave(file.path(out_fig, "FigS_kitome_summary_median_max.png"),
       p_kitome_summary, width = 5.5, height = 4, dpi = 300)
ggsave(file.path(out_fig, "FigS_kitome_summary_median_max.svg"),
       p_kitome_summary, width = 5.5, height = 4)
