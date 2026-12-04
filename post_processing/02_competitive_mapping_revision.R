# =============================================================================
# top1_authentication_FULL.R
# ─ LITERATURE ANCHORS ───────────────────────────────────────────────────
#   Briggs et al. 2007, PNAS                — aDNA damage description
#   Briggs et al. 2010, NAR                  — UDG protocol residual damage
#   Pedersen & Quinlan 2018, Bioinformatics  — mosdepth (breadth vs depth)
#   Skoglund et al. 2014, PNAS               — PMD; pos-1 C→T canonical
#   Furtwängler et al. 2018, Sci Rep         — UDG ancient bacterial data
#   Hübler et al. 2019, Genome Biol          — HOPS / competitive mapping
#   Eisenhofer 2019, Trends Microbiol        — kitome contamination
#   Salter et al. 2014, BMC Biol             — reagent contaminants
#   Neukamm et al. 2021, Bioinformatics      — DamageProfiler ≥200-read floor
#   Pochon et al. 2023, Comm Biol            — aMeta; breadth ≥ 5% minimum
#   Borry et al. 2020, Nat Commun            — sedaDNA MAG approach
#   Klapper et al. 2023, Science             — ancient BGCs from MAGs
#   Guinet et al. 2025, Cell                 — mammoth-gut sedaDNA pipeline
# =============================================================================
# =============================================================================
# PART 0 — Setup
# =============================================================================
pkgs <- c("dplyr", "tidyr", "tibble", "readr", "stringr", "purrr",
          "ggplot2", "scales", "ggrepel", "RColorBrewer", "viridisLite")
invisible(lapply(pkgs, function(p) {
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p, quiet = TRUE)
  library(p, character.only = TRUE)
}))

# Guard against Bioconductor masking dplyr verbs
filter <- dplyr::filter
select <- dplyr::select
rename <- dplyr::rename
slice  <- dplyr::slice

# Paths
BASE_1       <- "../2551_Tables/compMap/top1_species/"
TAX_DIR      <- file.path(BASE_1, "bam_bt2/competitive")
MOSDEPTH_DIR <- file.path(BASE_1, "mosdepth_candidates")
DP_DIR       <- file.path(BASE_1, "damageprofiler")

# base_dir <- normalizePath("~/Documents/UiO/Stickelbacks", mustWork = TRUE)
out_fig  <- "revision_analyses/output_damage_check" 
out_tab  <- "revision_analyses/output_damage_check"
out_rds  <- "revision_analyses/output_damage_check"


# ── PRIMARY thresholds (defined ONCE, used everywhere) ──────────────────────
THRESH_CT        <- 0.05   # pos-1 5'C→T (PRIMARY metric)
THRESH_GA        <- 0.03   # pos-1 3'G→A
MIN_PASS_SAMPLES <- 2L     # require this many samples per genus passing

# Coverage tiers (paired 2-D — both axes increase per tier)
TIERS <- list(
  lenient = list(breadth = 0.01, cov = 0.05),
  medium  = list(breadth = 0.05, cov = 0.10),
  strict  = list(breadth = 0.10, cov = 0.20)
)

# Theme
theme_dmg <- theme_bw(base_size = 12) +
  theme(
    panel.grid.major.x = element_line(colour = "grey92", linewidth = 0.3),
    panel.grid.major.y = element_blank(),
    panel.grid.minor   = element_blank(),
    axis.text.x        = element_text(angle = 45, hjust = 1, face = "italic", size = 12),
    axis.text.y        = element_text(size = 12),
    legend.position    = "right",
    strip.background   = element_rect(fill = "grey95"),
    plot.title         = element_text(size = 11),
    plot.subtitle      = element_text(size = 10, colour = "grey40")
  )

save_panel <- function(plot, name, w, h) {
  ggsave(file.path(out_fig, paste0(name, ".svg")),
         plot, width = w, height = h, device = "svg")
  ggsave(file.path(out_fig, paste0(name, ".png")),
         plot, width = w, height = h, device = "png", dpi = 300)
  message("Saved: ", name)
}

excl_genera_kitome <- file.path("my_tabels/Kitome_data.xlsx")

Kitome_data <- read.csv("my_tabels/Kitome_data.csv")

# Expected pre-loaded objects (declare them so missing-object errors are clear)
required_objects <- c(
  "meta", "meta_ord", "species_lookup", "taxid_lookup",
  "K_species", "sample_cols", "env_order", "cols_env",
  "Kitome_data", "save_panel"
)
missing_obj <- required_objects[!sapply(required_objects, exists)]
if (length(missing_obj) > 0) {
  stop("Missing required objects in session: ",
       paste(missing_obj, collapse = ", "))
}

K <- read.delim(file.path("my_tables/taxpasta_with_lineage.keep0.tsv"),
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

species_lookup <- K_species %>%
  select(taxonomy_id, name, domain, phylum, class, order, family, genus, species) %>%
  distinct()

# Add genus-rank rows in case DamageProfiler ran on genus-level references
genus_lookup <- K %>%
  filter(rank == "genus",
         domain %in% c("Bacteria", "Archaea", "Eukaryota", "Viruses")) %>%
  mutate(
    taxonomy_id = as.character(taxonomy_id),
    species     = name
  ) %>%
  select(taxonomy_id, name, domain, phylum, class,
         order, family, genus = name, species) %>%
  distinct()

taxid_lookup <- bind_rows(
  species_lookup %>% mutate(taxonomy_id = as.character(taxonomy_id)),
  genus_lookup   %>% mutate(taxonomy_id = as.character(taxonomy_id))
) %>%
  distinct(taxonomy_id, .keep_all = TRUE)


cat("Unique taxids in lookup:", nrow(taxid_lookup), "\n")
cat("Unique genera in lookup:", n_distinct(taxid_lookup$genus), "\n")


# =============================================================================
# PART 1 — Build top-1-species-per-genus reference panel
# =============================================================================

build_top1_panel <- FALSE   # set TRUE to (re)build; default skips this block

if (build_top1_panel) {
  tax_3 <- read.csv(
    "Supplementary_Table/Supplementary Table_S14.csv",
    check.names = FALSE
  )
  nr2 <- readRDS("2551_dataframes/candidates_final_v3.rds")
  
  chloro_summary <- nr2 %>%
    filter(species == "Chlorobium phaeovibrioides") %>%
    mutate(
      envs_any  = if ("envs_any"  %in% names(.)) envs_any  else "",
      sites_any = if ("sites_any" %in% names(.)) sites_any else ""
    ) %>%
    group_by(TaxID, genus, species, domain, phylum, class, order, family) %>%
    summarise(
      n_samples_total        = n_distinct(Sample),
      n_samples_cov_ge1      = sum(Breadth_of_Coverage > 0, na.rm = TRUE),
      n_samples_breadth_ge05 = sum(Breadth_of_Coverage >= 0.05, na.rm = TRUE),
      max_mean_coverage      = max(Mean_Coverage, na.rm = TRUE),
      max_breadth            = max(Breadth_of_Coverage, na.rm = TRUE),
      envs_any  = paste(sort(unique(envs_any[!is.na(envs_any) & envs_any != ""])),
                        collapse = "; "),
      sites_any = paste(sort(unique(sites_any[!is.na(sites_any) & sites_any != ""])),
                        collapse = "; "),
      .groups = "drop"
    ) %>%
    mutate(tax_name = species)
  
  tax_all <- bind_rows(
    tax_3 %>% as_tibble(),
    chloro_summary %>% anti_join(tax_3, by = "TaxID")
  )
  
  forced_species <- c(
    "Chlorobium phaeovibrioides",   "Sulfuriferula plumbiphila",
    "Sulfuriferula sp. GW1",        "Synechococcus sp. SynAce01",
    "Cyanobium sp. NS01"
  )
  
  top1_per_genus <- tax_all %>%
    as_tibble() %>%
    mutate(
      forced = tax_name %in% forced_species,
      active = (n_samples_breadth_ge05 > 0) |
        (max_mean_coverage      >= 0.3) |
        (n_samples_cov_ge1      > 0)
    ) %>%
    arrange(genus,
            desc(forced), desc(active),
            desc(n_samples_breadth_ge05),
            desc(max_breadth), desc(max_mean_coverage),
            desc(n_samples_cov_ge1), TaxID) %>%
    group_by(genus) %>%
    filter(row_number() == 1L) %>%
    ungroup()
  
  write.table(top1_per_genus %>% select(genus, TaxID),
              "output_damage_check/top1_species_per_genus.tsv",
              sep = "\t", quote = FALSE, row.names = FALSE)
}


# =============================================================================
# PART 2 — Load competitive-mapping outputs (post-SLURM)
# =============================================================================
tax_files <- list.files("../2551_Tables/compMap/top1_species//bam_bt2/competitive", pattern = "taxid_report\\.tsv$",
                        full.names = TRUE, recursive = TRUE)

all_tax <- map_dfr(tax_files, function(f) {
  df <- read_tsv(f, show_col_types = FALSE)
  if (!"sample" %in% names(df) && !"Sample" %in% names(df)) {
    df$Sample <- str_remove(basename(f), "\\.taxid_report\\.tsv$")
  }
  df
})
if ("sample" %in% names(all_tax) && !"Sample" %in% names(all_tax)) {
  all_tax <- mutate(all_tax, Sample = sample)
}

cat(sprintf("\n=== COMP-MAPPING TAXID REPORTS ===\n"))
cat(sprintf("Rows: %d | Samples: %d | TaxIDs: %d\n",
            nrow(all_tax), n_distinct(all_tax$Sample), n_distinct(all_tax$taxid)))


# =============================================================================
# PART 3 — Coverage (mosdepth) — CORRECTED breadth handling
# =============================================================================
summary_files <- list.files("../2551_Tables/compMap/top1_species//mosdepth_candidates",
                            pattern = "\\.mosdepth\\.summary\\.txt$",
                            full.names = TRUE)
dist_files    <- list.files("../2551_Tables/compMap/top1_species//mosdepth_candidates",
                            pattern = "\\.mosdepth\\.global\\.dist\\.txt$",
                            full.names = TRUE)

parse_prefix <- function(f, suffix) {
  str_match(basename(f), paste0("^([A-Za-z0-9]+)_([0-9]+)", fixed(suffix)))
}

mean_cov <- map_dfr(summary_files, function(f) {
  m <- parse_prefix(f, ".mosdepth.summary.txt")
  if (is.na(m[1, 1])) return(NULL)
  x <- read_tsv(f, show_col_types = FALSE,
                col_names = c("chrom", "length", "bases", "mean", "min", "max"),
                skip = 1)
  total_row <- x[x$chrom == "total", , drop = FALSE]
  if (nrow(total_row) == 0) return(NULL)
  tibble(
    Sample        = m[1, 2],
    TaxID         = as.integer(m[1, 3]),
    Mean_Coverage = as.numeric(total_row$mean[1]),
    Ref_Length    = as.numeric(total_row$length[1]),
    Bases_Covered = as.numeric(total_row$bases[1])
  )
})

breadth <- map_dfr(dist_files, function(f) {
  m <- parse_prefix(f, ".mosdepth.global.dist.txt")
  if (is.na(m[1, 1])) return(NULL)
  x <- read_tsv(f, show_col_types = FALSE,
                col_names = c("region", "threshold", "fraction"))
  # Base-R indexing — immune to dplyr masking
  idx <- which(x$region == "total" & x$threshold == 1)
  b   <- if (length(idx) == 0) NA_real_ else as.numeric(x$fraction[idx[1]])
  tibble(Sample = m[1, 2], TaxID = as.integer(m[1, 3]),
         Breadth_of_Coverage = b)
})

taxon_cov <- mean_cov %>%
  left_join(breadth, by = c("Sample", "TaxID")) %>%
  mutate(Breadth_of_Coverage = tidyr::replace_na(Breadth_of_Coverage, 0))

stopifnot(all(taxon_cov$Breadth_of_Coverage >= -1e-9 &
                taxon_cov$Breadth_of_Coverage <=  1 + 1e-9))

cat(sprintf("\nPairs with mean depth > 1× (high-coverage taxa): %d\n",
            sum(taxon_cov$Mean_Coverage > 1)))
# =============================================================================
# PART 4 — evenness_core + paired strictness tiers + panel_taxid_flagged
# =============================================================================
evenness_core <- taxon_cov %>%
  mutate(
    TaxID          = as.integer(TaxID),
    MeanCoverage   = as.numeric(Mean_Coverage),
    BreadthOfCover = as.numeric(Breadth_of_Coverage)
  ) %>%
  left_join(
    species_lookup %>%
      mutate(taxonomy_id = as.integer(taxonomy_id),
             TaxID       = taxonomy_id,
             tax_name    = name),
    by = "TaxID"
  ) %>%
  left_join(
    meta %>% select(sample, EnvironmentCombined, Site_clean) %>%
      mutate(Sample = sample),
    by = "Sample"
  )

# Paired-tier passes helper
passes <- function(b, c, tier_name) {
  tier <- TIERS[[tier_name]]
  b >= tier$breadth & c >= tier$cov
}

panel_taxid_base <- evenness_core %>%
  distinct(TaxID, tax_name, .keep_all = TRUE) %>%
  transmute(TaxID, tax_name, genus, species, domain, phylum,
            class, order, family)

panel_taxid_stats <- evenness_core %>%
  group_by(TaxID) %>%
  summarise(
    n_samples_total = n_distinct(Sample),
    n_lenient = n_distinct(Sample[passes(BreadthOfCover, MeanCoverage, "lenient")]),
    n_medium  = n_distinct(Sample[passes(BreadthOfCover, MeanCoverage, "medium")]),
    n_strict  = n_distinct(Sample[passes(BreadthOfCover, MeanCoverage, "strict")]),
    max_mean_coverage = max(MeanCoverage,   na.rm = TRUE),
    max_breadth       = max(BreadthOfCover, na.rm = TRUE),
    .groups = "drop"
  )

panel_taxid_flagged <- panel_taxid_base %>%
  left_join(panel_taxid_stats, by = "TaxID") %>%
  mutate(
    flag_lenient = n_lenient > 0,
    flag_medium  = n_medium  > 0,
    flag_strict  = n_strict  > 0,
    strictness   = case_when(
      flag_strict  ~ "strict",
      flag_medium  ~ "medium",
      flag_lenient ~ "lenient",
      TRUE         ~ "none"
    )
  )

cat("\n=== COVERAGE TIER TALLY ===\n")
print(panel_taxid_flagged %>% filter(strictness != "none") %>%
        count(strictness, name = "n_taxids"))

# Focal taxa sanity check
focal_taxids   <- c(261284, 1916956, 171865, 3345111, 1094)

cat("\n=== STRICT+MEDIUM TAXA (with flag_status) ===\n")
strict_medium_overview <- panel_taxid_flagged %>%
  filter(strictness %in% c("strict", "medium")) %>%
  mutate(
    in_focal_v3 = TaxID %in% focal_taxids,
    in_kitome   = genus %in% Kitome_data,
    biologically_implausible = TaxID == 1457153,
    flag_status = case_when(
      biologically_implausible ~ "biologically_implausible",
      in_focal_v3              ~ "focal_v3",
      in_kitome                ~ "kitome_conflict",
      TRUE                     ~ "NEW"
    )
  ) %>%
  arrange(factor(strictness, levels = c("strict", "medium")),
          factor(flag_status,
                 levels = c("focal_v3", "forced", "NEW",
                            "kitome_conflict", "biologically_implausible")),
          genus)

print(strict_medium_overview %>%
        select(strictness, flag_status, genus, species, TaxID,
               n_strict, n_medium, max_breadth, max_mean_coverage),
      n = Inf)

# write_csv(panel_taxid_flagged %>% filter(strictness != "none"),
#            file.path(out_tab, "remov_kit_Supp_panel_taxid_flagged.csv"))

# write_csv(evenness_core,
#           file.path(out_tab, "evenness_core.csv"))
# =============================================================================
# PART 5 — Parse DamageProfiler folders
# =============================================================================
all_dp_folders <- list.dirs(DP_DIR, recursive = FALSE, full.names = TRUE)
cat(sprintf("\nDamageProfiler folders: %d\n", length(all_dp_folders)))

folder_df <- tibble(
  folder    = basename(all_dp_folders),
  full_path = all_dp_folders
) %>%
  tidyr::separate(folder, into = c("sample", "taxid"),
                  sep = "_(?=[0-9]+$)", extra = "merge", fill = "right") %>%
  mutate(taxid = as.character(taxid))

read_freq_file <- function(path, type) {
  tryCatch({
    lines <- readLines(path, warn = FALSE)
    lines <- lines[!grepl("^#|^pos|^Pos", lines)]
    if (length(lines) == 0) return(NULL)
    df <- read.table(text = paste(lines, collapse = "\n"),
                     header = FALSE, sep = "\t",
                     col.names = c("pos", "freq"),
                     stringsAsFactors = FALSE)
    df$type <- type
    df$pos  <- as.integer(df$pos)
    df$freq <- as.numeric(df$freq)
    df
  }, error = function(e) NULL)
}

extract_pos <- function(dat, positions = 1L) {
  if (is.null(dat) || nrow(dat) == 0) return(NA_real_)
  v <- dat$freq[dat$pos %in% positions]
  if (length(v) == 0) return(NA_real_)
  mean(v, na.rm = TRUE)
}

damage_raw <- folder_df %>%
  mutate(
    path_5p = file.path(full_path, "5pCtoT_freq.txt"),
    path_3p = file.path(full_path, "3pGtoA_freq.txt")
  ) %>%
  rowwise() %>%
  mutate(
    dat_5p = list(read_freq_file(path_5p, "5p_CtoT")),
    dat_3p = list(read_freq_file(path_3p, "3p_GtoA"))
  ) %>%
  ungroup()

#saveRDS(damage_raw, file.path(out_rds, "damage_raw.rds"))

# =============================================================================
# PART 6 — Compute per-pair damage: pos-1 (PRIMARY) and pos-1–3 (sensitivity)
# =============================================================================
damage_summary <- damage_raw %>%
  mutate(
    ct_5p_pos1 = map_dbl(dat_5p, ~ extract_pos(.x, 1L)),
    ct_5p_p13  = map_dbl(dat_5p, ~ extract_pos(.x, 1:3)),
    ga_3p_pos1 = map_dbl(dat_3p, ~ extract_pos(.x, 1L)),
    ga_3p_p13  = map_dbl(dat_3p, ~ extract_pos(.x, 1:3))
  ) %>%
  select(sample, taxid, ct_5p_pos1, ct_5p_p13, ga_3p_pos1, ga_3p_p13)

damage_annotated <- damage_summary %>%
  left_join(taxid_lookup %>% mutate(taxid = as.character(taxonomy_id)),
            by = "taxid") %>%
  left_join(meta_ord %>%
              select(sample, EnvironmentCombined, Site_clean, depth_mid_cm),
            by = "sample") %>%
  mutate(EnvironmentCombined = factor(EnvironmentCombined, levels = env_order),
         auth_pass_primary = ct_5p_pos1 >= THRESH_CT &
           ga_3p_pos1 >= THRESH_GA)

cat(sprintf("\nDamage rows: %d  | NAs in ct_5p_pos1: %d\n",
            nrow(damage_annotated), sum(is.na(damage_annotated$ct_5p_pos1))))

 # write_csv(damage_annotated,
 #           file.path(out_tab, "DamageProfiler_annotated_all.csv"))

# =============================================================================
# PART 7 — Read counts (Kraken2) for genus-level weighting
# =============================================================================
reads_per_taxid_long <- K_species %>%
  mutate(taxonomy_id = as.character(taxonomy_id)) %>%
  select(taxid = taxonomy_id, all_of(sample_cols)) %>%
  pivot_longer(cols = all_of(sample_cols),
               names_to  = "sample_raw",
               values_to = "reads") %>%
  mutate(sample = str_extract(sample_raw, "^[A-Z]{3}\\d+")) %>%
  filter(!is.na(reads), reads > 0, !is.na(sample)) %>%
  group_by(sample, taxid) %>%
  summarise(reads = sum(reads), .groups = "drop")

# =============================================================================
# PART 8 — Genus-level damage (read-weighted)
#
# PRIMARY columns: ct_p1_wmean, ga_p1_wmean  (pos-1, used downstream)
# SECONDARY:       ct_p13_wmean, ga_p13_wmean (pos-1–3, sensitivity only)
# =============================================================================
damage_genus_all <- damage_annotated %>%
  filter(!is.na(genus)) %>%
  left_join(reads_per_taxid_long, by = c("sample", "taxid")) %>%
  mutate(reads = replace_na(reads, 1L)) %>%
  group_by(sample, genus, domain, phylum,
           EnvironmentCombined, Site_clean, depth_mid_cm) %>%
  summarise(
    # PRIMARY (pos-1)
    ct_p1_wmean  = weighted.mean(ct_5p_pos1, w = reads, na.rm = TRUE),
    ga_p1_wmean  = weighted.mean(ga_3p_pos1, w = reads, na.rm = TRUE),
    # SECONDARY (pos-1–3 mean — for sensitivity)
    ct_p13_wmean = weighted.mean(ct_5p_p13, w = reads, na.rm = TRUE),
    ga_p13_wmean = weighted.mean(ga_3p_p13, w = reads, na.rm = TRUE),
    n_species_taxids = n(),
    total_reads      = sum(reads, na.rm = TRUE),
    .groups          = "drop"
  ) %>%
  mutate(
    # PRIMARY authentication on pos-1
    auth_pass = ct_p1_wmean >= THRESH_CT & ga_p1_wmean >= THRESH_GA,
    auth_tier = case_when(
      ct_p1_wmean >= 0.10 ~ "High (>=10%)",
      ct_p1_wmean >= 0.05 ~ "Moderate (5-10%)",
      TRUE                ~ "Low (<5%)"
    ),
    auth_tier = factor(auth_tier,
                       levels = c("High (>=10%)", "Moderate (5-10%)", "Low (<5%)"))
  )

# Sanity check: weighting actually doing something
weighting_check <- damage_genus_all %>%
  summarise(
    n_pairs            = n(),
    n_total_reads_eq_1 = sum(total_reads == 1),
    median_total_reads = median(total_reads),
    median_n_species   = median(n_species_taxids)
  )
cat("\n=== WEIGHTING SANITY ===\n")
print(weighting_check)

if (weighting_check$n_total_reads_eq_1 / weighting_check$n_pairs > 0.10) {
  warning("More than 10% of (sample,genus) pairs have total_reads = 1. ",
          "Check that reads_per_taxid_long join keys match damage_annotated.")
}

# write_csv(damage_genus_all,
#           file.path(out_tab, "DamageProfiler_genus_aggregated_all.csv"))
# 

# =============================================================================
# PART 9 — Threshold sensitivity grid (supplementary)
# =============================================================================
sensitivity_grid <- tibble::tribble(
  ~tier,                  ~metric,    ~ct_thr, ~ga_thr,
  "strict",               "pos-1",    0.10,    0.05,
  "standard",             "pos-1",    0.05,    0.03,        # PRIMARY
  "UDG-lenient",          "pos-1",    0.05,    0.02,
  "5'-only",              "pos-1",    0.05,    NA_real_,
  "pos-1-3 (sensitivity)", "pos-1-3", 0.05,    0.03
)

apply_rule <- function(row) {
  ct_col <- if (row$metric == "pos-1") "ct_p1_wmean" else "ct_p13_wmean"
  ga_col <- if (row$metric == "pos-1") "ga_p1_wmean" else "ga_p13_wmean"
  pass <- damage_genus_all[[ct_col]] >= row$ct_thr
  if (!is.na(row$ga_thr)) {
    pass <- pass & damage_genus_all[[ga_col]] >= row$ga_thr
  }
  damage_genus_all %>%
    mutate(pass = pass) %>%
    group_by(genus) %>%
    summarise(n_pass = sum(pass, na.rm = TRUE), .groups = "drop") %>%
    filter(n_pass >= MIN_PASS_SAMPLES) %>%
    pull(genus)
}

sensitivity_grid <- sensitivity_grid %>%
  rowwise() %>%
  mutate(pass_genera = list(apply_rule(across())),
         n_genera    = length(pass_genera)) %>%
  ungroup()

standard_set <- sensitivity_grid$pass_genera[[
  which(sensitivity_grid$tier == "standard")]]

sens_summary <- sensitivity_grid %>%
  select(tier, metric, ct_thr, ga_thr, n_genera) %>%
  rowwise() %>%
  mutate(
    genera_added_vs_standard = length(setdiff(
      sensitivity_grid$pass_genera[[which(sensitivity_grid$tier == tier)]],
      standard_set)),
    genera_lost_vs_standard  = length(setdiff(
      standard_set,
      sensitivity_grid$pass_genera[[which(sensitivity_grid$tier == tier)]]))
  ) %>%
  ungroup()

cat("\n=== THRESHOLD SENSITIVITY ===\n")
print(sens_summary)
# write_csv(sens_summary, file.path(out_tab, "DamageProfiler_threshold_sensitivity.csv"))


focal_meta <- read_csv(file.path(out_tab, "26515_focal_meta.csv"))
focal_genera <- focal_meta$taxon

genus_summary <- damage_genus_all %>%
  filter(domain %in% c("Bacteria", "Archaea")) %>%
  group_by(genus) %>%
  summarise(
    n          = n(),
    median_ct  = median(ct_p1_wmean, na.rm = TRUE),
    pct_above5 = mean(ct_p1_wmean >= 0.05, na.rm = TRUE) * 100,
    .groups    = "drop"
  ) %>%
  filter(n >= 3) %>%
  arrange(desc(median_ct)) %>%
  mutate(is_focal = genus %in% focal_genera)

# Diagnostic: which focals are present / absent in damage data?
cat("\n=== Focal genera coverage in damage panel ===\n")
focal_status <- tibble(genus = focal_genera) %>%
  left_join(genus_summary %>% select(genus, n, median_ct), by = "genus") %>%
  mutate(included = !is.na(n))
print(focal_status, n = Inf)

# =============================================================================
# Final panel set: top 10 by median + all focal genera (with n >= 3)
# =============================================================================
genus_damage_top <- genus_summary %>%
  mutate(in_top10 = row_number() <= 10) %>%
  filter(in_top10 | is_focal) %>%
  mutate(
    genus_f    = factor(genus, levels = rev(genus)),   # highest median = top of plot
    auth_level = case_when(
      median_ct >= 0.10 ~ "High (>=10%)",
      median_ct >= 0.05 ~ "Moderate (5-10%)",
      TRUE              ~ "Low (<5%)"
    ),
    auth_level = factor(auth_level, levels = names(auth_cols))
  )

cat("\n=== Genera in panel C ===\n")
cat("Total:", nrow(genus_damage_top),
    "| top-10 only:",  sum(genus_damage_top$in_top10  & !genus_damage_top$is_focal),
    "| focal only:",   sum(!genus_damage_top$in_top10 &  genus_damage_top$is_focal),
    "| both:",         sum(genus_damage_top$in_top10  &  genus_damage_top$is_focal), "\n")
print(genus_damage_top %>%
        select(genus, n, median_ct, auth_level, is_focal, in_top10) %>%
        as.data.frame())

cat("\n=== Top 20 genera by median 5' C->T ===\n")
print(genus_damage_top %>%
        select(genus, n, median_ct, pct_above5, auth_level, is_focal) %>%
        as.data.frame())

# Rebuild top20, strip_data, y_face the same way you had them earlier
top20 <- genus_damage_top |>
  arrange(desc(median_ct)) |>
  slice_head(n = 20) |>
  select(genus, auth_level, is_focal, n)

strip_data <- damage_genus_all |>
  filter(domain %in% c("Bacteria", "Archaea")) |>
  semi_join(top20, by = "genus") |>
  left_join(top20 |> select(genus, auth_level), by = "genus") |>
  mutate(genus_f = factor(genus, levels = rev(top20$genus)))

strip_data <- strip_data %>% 
  filter(!EnvironmentCombined == "NA")
# Ensure EnvironmentCombined is a factor with desired levels
strip_data <- strip_data |>
  mutate(
    EnvironmentCombined = factor(
      EnvironmentCombined,
      levels = c("Marine", "Transient", "Freshwater")
    )
  )

# Y-axis face is already computed earlier as y_face
# cols_env already defined:
# cols_env <- c(Marine = "#CD5C5C",
#               Transient = "#71797E",
#               Freshwater = "#4682B4")

pDam_C <- ggplot(strip_data, aes(y = genus_f, x = ct_p1_wmean)) +
  # Background bands: low / medium / high damage
  annotate(
    "rect",
    xmin = 0.00, xmax = 0.05,
    ymin = -Inf, ymax = Inf,
    fill = "#f0f0f0", alpha = 0.30
  ) +
  annotate(
    "rect",
    xmin = 0.05, xmax = 0.10,
    ymin = -Inf, ymax = Inf,
    fill = "#fddbc7", alpha = 0.25
  ) +
  annotate(
    "rect",
    xmin = 0.10, xmax = 0.50,
    ymin = -Inf, ymax = Inf,
    fill = "#f4a582", alpha = 0.15
  ) +
  
  # Cutoff lines
  geom_vline(
    xintercept = 0.05,
    linetype = "dotted",
    colour = "#F4A582",
    linewidth = 0.4
  ) +
  geom_vline(
    xintercept = 0.10,
    linetype = "dashed",
    colour = "#B2182B",
    linewidth = 0.4
  ) +
  
  # Grey boxplots per genus
  geom_boxplot(
    aes(group = genus_f),
    width         = 0.55,
    fill          = "grey80",
    colour        = "grey30",
    linewidth     = 0.35,
    alpha         = 0.75,
    outlier.shape = NA,
    show.legend   = FALSE
  ) +
  
  # Sample×genus points colored by environment
  geom_jitter(
    aes(fill = EnvironmentCombined),
    height = 0.18,
    width  = 0,
    alpha  = 0.75,
    size   = 1.5,
    pch    = 21,
    color  = "black",
    stroke = 0.35
  ) +
  
  scale_fill_manual(
    values = cols_env,
    name   = "Environment",
    drop   = FALSE
  ) +
  
  scale_x_continuous(
    labels = percent_format(accuracy = 1),
    breaks = seq(0, 0.50, 0.10),
    expand = expansion(mult = c(0.02, 0.05))
  ) +
  coord_cartesian(
    xlim = c(0, 0.50),
    clip = "on"
  ) +
  
  labs(
    tag     = "C",
    title   = "Per-sample 5′ C→T per genus (top 20 by median; n ≥ 3 sample×genus pairs)",
    x       = "5′ C→T frequency (position 1)",
    y       = NULL,
    caption = paste(
      "Each dot = one sample×genus pair (read-weighted mean within that sample×genus).",
      "Grey boxplots show median, IQR, and 1.5×IQR whiskers across samples.",
      "Shading marks <5% (low), 5–10% (medium), and ≥10% (high).",
      "Focal (depth-correlated) genera in bold."
    )
  ) +
  
  theme_fig1 +
  theme(
    axis.text.y        = element_text(size = 11, face = y_face),
    axis.text.x        = element_text(size = 11),
    panel.grid.major.y = element_line(colour = "grey95", linewidth = 0.3),
    panel.grid.major.x = element_blank(),
    panel.border       = element_rect(colour = "grey70", fill = NA, linewidth = 0.4),
    plot.title         = element_text(size = 10, face = "plain"),
    plot.caption       = element_text(
      size = 7,
      colour = "grey30",
      hjust = 0,
      lineheight = 1.1
    ),
    legend.position    = "right",
    legend.title       = element_text(size = 12),
    legend.text        = element_text(size = 10)
  )


save_panel(pDam_C, file.path("FigS_Damage_overall_top1"), w = 5.5, h = 6)

# =============================================================================
# PART 10 — Final per-genus authentication summary
# =============================================================================
coverage_confirmed_genera <- panel_taxid_flagged %>%
  filter(strictness %in% c("strict", "medium")) %>%
  distinct(genus) %>%
  pull(genus)

genus_dmg_summary <- damage_genus_all %>%
  group_by(genus, domain, phylum) %>%
  summarise(
    n_samples          = n_distinct(sample),
    n_auth_pass        = sum(auth_pass, na.rm = TRUE),
    pct_auth_pass      = round(n_auth_pass / n_samples * 100, 1),
    median_ct_p1       = round(median(ct_p1_wmean,  na.rm = TRUE), 3),
    median_ga_p1       = round(median(ga_p1_wmean,  na.rm = TRUE), 3),
    median_ct_p13      = round(median(ct_p13_wmean, na.rm = TRUE), 3),
    median_ga_p13      = round(median(ga_p13_wmean, na.rm = TRUE), 3),
    total_reads_summed = sum(total_reads, na.rm = TRUE),
    median_n_species   = median(n_species_taxids),
    n_environments     = n_distinct(EnvironmentCombined),
    environments       = paste(sort(unique(as.character(EnvironmentCombined))),
                               collapse = "; "),
    .groups = "drop"
  ) %>%
  mutate(
    coverage_confirmed       = genus %in% coverage_confirmed_genera,
    in_kitome                = genus %in% excl_genera_kitome,
    biologically_implausible = genus == "Chlamydia",
    damage_authenticated     = n_auth_pass >= MIN_PASS_SAMPLES,
    status = case_when(
      biologically_implausible & damage_authenticated ~ "Damage but biologically implausible",
      biologically_implausible                          ~ "Biologically implausible",
      in_kitome & damage_authenticated                  ~ "Damage but kitome flag",
      in_kitome                                          ~ "Kitome flag",
      coverage_confirmed & damage_authenticated         ~ "DUAL: Damage + Coverage",
      coverage_confirmed & n_auth_pass == 1             ~ "Coverage + single damage hit",
      coverage_confirmed                                 ~ "Coverage-only (no damage)",
      damage_authenticated                               ~ "Damage-only (no coverage)",
      n_auth_pass == 1                                   ~ "Single damage hit (neither)",
      TRUE                                                ~ "Below threshold"
    )
  ) %>%
  arrange(desc(damage_authenticated), desc(coverage_confirmed),
          desc(n_auth_pass), desc(median_ct_p1))

cat("\n=== FINAL STATUS TALLY ===\n")
print(genus_dmg_summary %>% count(status, name = "n_genera") %>%
        arrange(desc(n_genera)))

cat("\n=== AUTHENTICATED + ADJACENT GENERA ===\n")
genus_dmg_summary %>%
  filter(status %in% c("DUAL: Damage + Coverage",
                       "Damage-only (no coverage)",
                       "Coverage-only (no damage)",
                       "Coverage + single damage hit",
                       "Damage but kitome flag",
                       "Damage but biologically implausible")) %>%
  select(status, genus, phylum, n_samples, n_auth_pass,
         median_ct_p1, median_ga_p1, total_reads_summed) %>%
  print(n = Inf)

 # write_csv(genus_dmg_summary,
 #           file.path(out_tab, "FINAL_genus_authentication_top1.csv"))

# =============================================================================
# PART 11 — Per-taxid damage for the 11 strict+medium taxa
# =============================================================================
strict_medium_taxids <- panel_taxid_flagged %>%
  filter(strictness %in% c("strict", "medium")) %>%
  mutate(taxid = as.character(TaxID)) %>%
  pull(taxid)

confirmed_pairs_chr <- evenness_core %>%
  filter(BreadthOfCover >= TIERS$medium$breadth,
         MeanCoverage   >= TIERS$medium$cov) %>%
  transmute(sample = Sample, taxid = as.character(TaxID))

confirmed_dmg_summary <- damage_annotated %>%
  filter(taxid %in% strict_medium_taxids) %>%
  inner_join(confirmed_pairs_chr, by = c("sample", "taxid")) %>%
  group_by(genus, taxid, species) %>%
  summarise(
    n_samples     = n_distinct(sample),
    median_ct     = round(median(ct_5p_pos1, na.rm = TRUE), 3),
    median_ga     = round(median(ga_3p_pos1, na.rm = TRUE), 3),
    median_ct_p13 = round(median(ct_5p_p13,  na.rm = TRUE), 3),
    median_ga_p13 = round(median(ga_3p_p13,  na.rm = TRUE), 3),
    pct_ct_ge5    = round(mean(ct_5p_pos1 >= 0.05, na.rm = TRUE) * 100, 1),
    pct_ct_ge10   = round(mean(ct_5p_pos1 >= 0.10, na.rm = TRUE) * 100, 1),
    pct_ga_ge3    = round(mean(ga_3p_pos1 >= 0.03, na.rm = TRUE) * 100, 1),
    auth_pass     = median_ct >= THRESH_CT & median_ga >= THRESH_GA,
    .groups       = "drop"
  ) %>%
  arrange(desc(auth_pass), genus, desc(median_ct))

cat(sprintf("\n=== PER-TAXID DAMAGE (11 strict+medium taxa) ===\n"))
print(as.data.frame(confirmed_dmg_summary))
write_csv(confirmed_dmg_summary,
          file.path(out_tab, "confirmed_dmg_summary_top1.csv"))

missing_dmg <- setdiff(strict_medium_taxids, confirmed_dmg_summary$taxid)
if (length(missing_dmg) > 0) {
  cat(sprintf("\nMissing per-taxid damage (no medium-tier passing sample): %d\n",
              length(missing_dmg)))
  panel_taxid_flagged %>%
    filter(as.character(TaxID) %in% missing_dmg) %>%
    select(TaxID, species, n_medium, max_breadth, max_mean_coverage) %>%
    print()
}


out <- "revision_analyses/ouput_marginal_question"

# the one file that lets me reconcile everything myself
write_csv(genus_dmg_summary, file.path(out, "261123_genus_dmg_summary.csv"))

# the three genus lists, so I can see exactly who drops at each step
writeLines(sort(auth_genera),        file.path(out, "261123_auth_genera_85.txt"))
writeLines(sort(auth_genera_in_X),   file.path(out, "261123_auth_genera_in_X.txt"))
writeLines(sort(colnames(auth_rel)), file.path(out, "261123_auth_rel_61.txt"))

# and the two counts to print
length(auth_genera_in_X); ncol(X_rel_auth)
# =============================================================================
# PART 12 — Landscape annotation (foreground for landscape plot)
# =============================================================================

annot_species_top1 <- panel_taxid_flagged %>%
  filter(strictness %in% c("strict", "medium")) %>%
  mutate(taxid = as.character(TaxID)) %>%
  left_join(
    confirmed_dmg_summary %>%
      select(taxid, median_ct, median_ga, dmg_auth_pass = auth_pass),
    by = "taxid"
  ) %>%
  mutate(
    in_kitome                = genus %in% excl_genera_kitome,
    dmg_auth_pass            = replace_na(dmg_auth_pass, FALSE),
    biologically_implausible = TaxID == 1457153,
    auth_status = case_when(
      biologically_implausible ~ "Biologically implausible",
      in_kitome                ~ "Kitome flag",
      dmg_auth_pass            ~ "Damage + Coverage",
      TRUE                     ~ "Coverage-only"
    ),
    short_label = case_when(
      species == "Cyanobium sp. NS01"          ~ "Cyanobium NS01",
      species == "Synechococcus sp. SynAce01"  ~ "Synechococcus SynAce01",
      species == "Sulfuriferula plumbiphila"   ~ "S. plumbiphila",
      species == "Sulfuriferula sp. GW1"       ~ "Sulfuriferula GW1",
      species == "Chlorobium phaeovibrioides"  ~ "C. phaeovibrioides",
      species == "Chlamydia gallinacea"        ~ "C. gallinacea (?)",
      species == "Aeromonas hydrophila"        ~ "A. hydrophila",
      species == "Janthinobacterium tructae"   ~ "J. tructae",
      TRUE ~ str_trunc(species, 26)
    )
  ) %>%
  select(TaxID, taxid, genus, species, short_label, strictness,
         in_kitome, biologically_implausible, dmg_auth_pass,
         median_ct, median_ga, auth_status)

cat("\n=== ANNOTATION TABLE (11 taxa) ===\n")
print(as.data.frame(annot_species_top1))
# write_csv(annot_species_top1, file.path(out_tab, "annot_species_top1.csv"))

# =============================================================================
# PART 13 — FIGURE 3: Damage-authenticated genera, per-environment boxplot
# =============================================================================
PLOT_GENERA <- genus_dmg_summary %>%
  filter(!in_kitome, !biologically_implausible,
         (coverage_confirmed | damage_authenticated)) %>%
  pull(genus)

cat(sprintf("\nPlotting %d genera (kitome and implausible excluded)\n",
            length(PLOT_GENERA)))

plot_genus_dmg <- damage_genus_all %>%
  filter(genus %in% PLOT_GENERA,
         !is.na(ct_p1_wmean),
         !is.na(EnvironmentCombined))

genus_order <- plot_genus_dmg %>%
  group_by(phylum, genus) %>%
  summarise(med = median(ct_p1_wmean, na.rm = TRUE), .groups = "drop") %>%
  arrange(phylum, desc(med)) %>%
  pull(genus)

plot_genus_dmg <- plot_genus_dmg %>%
  mutate(genus_f = factor(genus, levels = genus_order))

phylum_blocks <- plot_genus_dmg %>%
  distinct(genus, phylum) %>%
  mutate(genus = factor(genus, levels = genus_order)) %>%
  arrange(genus) %>%
  mutate(x_pos = as.integer(genus)) %>%
  group_by(phylum) %>%
  summarise(xmin  = min(x_pos) - 0.5,
            xmax  = max(x_pos) + 0.5,
            shade = cur_group_id() %% 2 == 0,
            .groups = "drop")

genus_label_df <- tibble(genus = levels(plot_genus_dmg$genus_f)) %>%
  mutate(cov_conf = genus %in% coverage_confirmed_genera,
         label    = if_else(cov_conf, paste0("\u2605 ", genus), genus))

p_genus_dmg <- ggplot(plot_genus_dmg,
                      aes(x = genus_f, y = ct_p1_wmean)) +
  geom_rect(data = filter(phylum_blocks, shade),
            aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf),
            inherit.aes = FALSE, fill = "grey96", colour = NA) +
  geom_hline(yintercept = THRESH_CT, linetype = "dashed",
             colour = "grey50", linewidth = 0.5) +
  geom_hline(yintercept = 0.10, linetype = "dashed",
             colour = "#B2182B", linewidth = 0.5) +
  geom_boxplot(aes(fill = EnvironmentCombined,
                   group = interaction(genus_f, EnvironmentCombined)),
               outlier.shape = NA, alpha = 0.45, linewidth = 0.35, width = 0.65,
               colour = "grey30",
               position = position_dodge(width = 0.75)) +
  geom_point(aes(fill = EnvironmentCombined, shape = Site_clean,
                 group = EnvironmentCombined),
             colour = "black", stroke = 0.45, size = 2.2, alpha = 0.75,
             position = position_jitterdodge(jitter.width = 0.12, dodge.width = 0.75)) +
  annotate("text",
           x = (phylum_blocks$xmin + phylum_blocks$xmax) / 2,
           y = Inf, label = phylum_blocks$phylum,
           vjust = 1.5, size = 2.8,
           fontface = "italic", colour = "grey30") +
  scale_x_discrete(labels = setNames(genus_label_df$label, genus_label_df$genus)) +
  scale_fill_manual(values = cols_env, name = "Environment") +
  scale_shape_manual(values = c(J1 = 21, J3 = 24, J4 = 22), name = "Site") +
  scale_y_continuous(labels = percent_format(accuracy = 1),
                     limits = c(0, NA),
                     expand = expansion(mult = c(0.02, 0.10))) +
  labs(
    title    = "5\u2032 C\u2192T at position 1 \u2014 damage-authenticated genera (read-weighted)",
    subtitle = sprintf(
      "Thresholds: CT \u2265 %.0f%%, GA \u2265 %.0f%% in \u2265 %d samples; \u2605 = also coverage-confirmed at medium+ tier",
      THRESH_CT * 100, THRESH_GA * 100, MIN_PASS_SAMPLES),
    x = NULL,
    y = "C\u2192T at position 1 (read-weighted mean)",
    caption = sprintf("n = %d sample\u00d7genus pairs across %d genera; phyla shaded in alternating bands",
                      nrow(plot_genus_dmg), n_distinct(plot_genus_dmg$genus))
  ) +
  theme_dmg +
  theme(axis.text.x = element_text(size = 10, angle = 45, hjust = 1, face = "italic")) +
  guides(fill  = guide_legend(override.aes = list(shape = 21, colour = "black", size = 3)),
         shape = guide_legend(override.aes = list(fill = "grey70", colour = "black", size = 3)))

# save_panel(p_genus_dmg,
#            file.path(out_fig, "FigS_damage_authenticated_genera"),
#            w = max(8, 0.55 * length(genus_order)), h = 5.5)


# =============================================================================
# PART 13.1 — Per-genus damage decay plots (coverage-confirmed genera only)
# Style: thin per-sample lines coloured by environment,
#        thick median line per environment, dashed 5% threshold
#
# Requires:
#   - DP_DIR: path to damageProfiler output directories (sample_taxid/)
#   - annot_species_top1: from PART 12 — taxid + genus + auth_status
#   - damage_annotated: from earlier parts — sample × taxid damage values
#   - cols_env: named colour vector for EnvironmentCombined
#   - meta_mod: sample metadata with EnvironmentCombined
#   - FIG_DIR: output directory
# =============================================================================

# --- 1. Identify coverage-confirmed genera to plot --------------------------
plot_genera <- annot_species_top1 %>%
  filter(auth_status %in% c("Damage + Coverage", "Coverage-only")) %>%
  distinct(genus, taxid) %>%
  mutate(taxid = as.character(taxid))

cat(sprintf("Coverage-confirmed genera to plot: %d\n", n_distinct(plot_genera$genus)))
print(plot_genera %>% select(genus, taxid))

# --- 2. Decay curve parser --------------------------------------------------
# Reads the full position × frequency table from damageProfiler output
# Returns NULL silently if files are missing (skips incomplete runs)
parse_decay_full <- function(pair_dir, end = c("5p", "3p")) {
  end     <- match.arg(end)
  fname   <- if (end == "5p") "5pCtoT_freq.txt" else "3pGtoA_freq.txt"
  fpath   <- file.path(pair_dir, fname)
  if (!file.exists(fpath)) return(NULL)
  
  pair   <- basename(pair_dir)
  sample <- str_extract(pair, "^SRR\\d+")
  taxid  <- str_extract(pair, "\\d+$")
  
  lines  <- readLines(fpath, warn = FALSE)
  data_lines <- lines[!grepl("^#", lines) & !grepl("^pos", lines) & nchar(lines) > 0]
  if (length(data_lines) < 5) return(NULL)
  
  mat <- str_split_fixed(data_lines, "\t", 2)
  tibble(
    sample   = sample,
    taxid    = taxid,
    position = as.integer(mat[, 1]),
    freq     = as.numeric(mat[, 2]),
    end      = end
  )
}

# --- 3. Load all decay curves for coverage-confirmed taxids -----------------
# Enumerate all pair_dirs matching sample_taxid pattern
all_pair_dirs <- list.dirs(DP_DIR, full.names = TRUE, recursive = FALSE)

# Filter to only taxids in plot_genera
target_taxids <- unique(plot_genera$taxid)

target_dirs <- all_pair_dirs[
  str_extract(basename(all_pair_dirs), "\\d+$") %in% target_taxids
]

cat(sprintf("Found %d sample×taxid directories for target genera\n",
            length(target_dirs)))

# Parse 5p C→T curves
decay_5p <- map_dfr(target_dirs, parse_decay_full, end = "5p")
decay_3p <- map_dfr(target_dirs, parse_decay_full, end = "3p")

decay_all <- bind_rows(decay_5p, decay_3p) %>%
  left_join(plot_genera %>% select(taxid, genus), by = "taxid") %>%
  left_join(
    meta_mod %>% select(sample, EnvironmentCombined, Site_clean),
    by = "sample"
  ) %>%
  filter(!is.na(genus), !is.na(EnvironmentCombined))

cat(sprintf("Decay curves loaded: %d sample×taxid×end rows\n", nrow(decay_all)))
cat(sprintf("Samples: %d | Genera: %d\n",
            n_distinct(decay_all$sample), n_distinct(decay_all$genus)))

# --- 4. Compute per-environment median curves per genus ---------------------
median_curves <- decay_all %>%
  group_by(genus, end, EnvironmentCombined, position) %>%
  summarise(
    freq_median = median(freq, na.rm = TRUE),
    n_samples   = n_distinct(sample),
    .groups     = "drop"
  ) %>%
  mutate(EnvironmentCombined = factor(EnvironmentCombined, levels = env_order))

# --- 5. Compute shared axis limits across all genera and ends ---------------
# x is always 1–15, fixed
# y: use the 99th percentile across all data to avoid outlier inflation
global_y_max_5p <- quantile(
  decay_all$freq[decay_all$end == "5p"], 0.99, na.rm = TRUE
)
global_y_max_3p <- quantile(
  decay_all$freq[decay_all$end == "3p"], 0.99, na.rm = TRUE
)

cat(sprintf("Shared y-axis limits: 5p = [0, %.3f]  3p = [0, %.3f]\n",
            global_y_max_5p, global_y_max_3p))

# --- 6. Plotting function with shared axes ----------------------------------
plot_damage_decay <- function(genus_id, end_type = "5p",
                              y_max = NULL) {
  
  thresh    <- if (end_type == "5p") THRESH_CT else THRESH_GA
  ylab      <- if (end_type == "5p") "C\u2192T substitution frequency" else
    "G\u2192A substitution frequency"
  title_end <- if (end_type == "5p") "5\u2032 C\u2192T" else "3\u2032 G\u2192A"
  
  sample_df <- decay_all %>%
    filter(genus == genus_id, end == end_type) %>%
    mutate(EnvironmentCombined = factor(EnvironmentCombined, levels = env_order))
  
  med_df <- median_curves %>%
    filter(genus == genus_id, end == end_type)
  
  n_samples_total <- n_distinct(sample_df$sample)
  
  auth_label <- annot_species_top1 %>%
    filter(genus == genus_id) %>%
    slice(1) %>%
    pull(auth_status)
  
  # Fall back to data max if y_max not supplied
  y_upper <- if (!is.null(y_max)) y_max else
    max(sample_df$freq, na.rm = TRUE) * 1.08
  
  ggplot() +
    
    geom_hline(yintercept = thresh, linetype = "dashed",
               colour = "grey50", linewidth = 0.45) +
    
    geom_line(
      data      = sample_df,
      aes(x     = position, y = freq,
          group = paste(sample, taxid),
          colour = EnvironmentCombined),
      linewidth = 0.25, alpha = 0.35
    ) +
    
    geom_line(
      data      = med_df,
      aes(x     = position, y = freq_median,
          colour = EnvironmentCombined,
          group  = EnvironmentCombined),
      linewidth = 1.4, alpha = 0.95
    ) +
    
    scale_colour_manual(
      values = cols_env, name = "Environment",
      guide  = guide_legend(override.aes = list(linewidth = 1.2, alpha = 1))
    ) +
    scale_x_continuous(
      breaks = c(1, 5, 10, 15),
      limits = c(1, 15),          # fixed across all panels
      expand = expansion(mult = c(0.01, 0.01))
    ) +
    scale_y_continuous(
      labels = scales::percent_format(accuracy = 1),
      limits = c(0, y_upper),     # shared across all panels
      expand = expansion(mult = c(0.01, 0.02))
    ) +
    labs(
      title    = sprintf("%s \u2014 %s  [n=%d]",
                         title_end, genus_id, n_samples_total),
      subtitle = sprintf("Status: %s | threshold: %.0f%%",
                         auth_label, thresh * 100),
      x        = sprintf("Position from %s read end (bp)",
                         if (end_type == "5p") "5\u2032" else "3\u2032"),
      y        = ylab
    ) +
    theme_dmg +
    theme(
      legend.position = "right",
      plot.title      = element_text(size = 9, face = "bold"),
      plot.subtitle   = element_text(size = 7.5, colour = "grey35")
    )
}

# --- 7. Generate panels with shared axes ------------------------------------
genera_to_plot <- unique(plot_genera$genus)

walk(genera_to_plot, function(g) {
  p5 <- plot_damage_decay(g, "5p", y_max = global_y_max_5p)
  p3 <- plot_damage_decay(g, "3p", y_max = global_y_max_3p)
  
  p_combined <- p5 + p3 +
    plot_layout(guides = "collect") &
    theme(legend.position = "right")
  
  fname <- sprintf("FigS_damage_decay_%s",
                   str_replace_all(g, "[^A-Za-z0-9]", "_"))
  save_panel(p_combined, file.path(fname), w = 7.0, h = 3.2)
  message(sprintf("Saved: %s", fname))
})

# =============================================================================
# PART 14 — Damage-confirmed genera: authentication summary table
# =============================================================================
# confirmed_dmg_summary is the per-taxid summary from your auth remap pipeline.
# We aggregate it to genus level here, requiring:
#   - reads >= 200, ct_5p_pos1 >= 0.05, ga_3p_pos1 >= 0.03  (your primary rule)

# Step 1: join damage_annotated (per sample×taxid) with reads
# reads_per_taxid_long must exist; rebuild if session was restarted
if (!exists("reads_per_taxid_long")) {
  reads_per_taxid_long <- K_species %>%
    mutate(taxonomy_id = as.character(taxonomy_id)) %>%
    select(taxid = taxonomy_id, all_of(sample_cols)) %>%
    pivot_longer(cols      = all_of(sample_cols),
                 names_to  = "sample",
                 values_to = "reads") %>%
    mutate(sample = str_extract(sample, "^SRR\\d+")) %>%
    filter(!is.na(reads), reads > 0)
}

auth_taxid_p17 <- damage_annotated %>%
  filter(!is.na(genus), genus != "",
         domain %in% c("Bacteria", "Archaea")) %>%
  left_join(reads_per_taxid_long, by = c("sample", "taxid")) %>%
  mutate(
    reads           = replace_na(reads, 0L),
    auth_taxid_pass = reads >= 200 &
      ct_5p_pos1 >= 0.05 &
      ga_3p_pos1 >= 0.03
  )

dmg_genus_auth_summary <- auth_taxid_p17 %>%
  group_by(genus, phylum, domain) %>%
  summarise(
    n_pairs_total    = n(),
    n_pairs_auth     = sum(auth_taxid_pass, na.rm = TRUE),
    n_samples_auth   = n_distinct(sample[auth_taxid_pass]),
    n_taxids_auth    = n_distinct(taxid[auth_taxid_pass]),
    median_ct_auth   = median(ct_5p_pos1[auth_taxid_pass], na.rm = TRUE),
    median_ga_auth   = median(ga_3p_pos1[auth_taxid_pass], na.rm = TRUE),
    median_ct_all    = median(ct_5p_pos1, na.rm = TRUE),
    damage_auth      = n_pairs_auth >= 1,
    .groups          = "drop"
  ) %>%
  filter(damage_auth) %>%
  arrange(phylum, desc(median_ct_all))

cat(sprintf("\n=== Damage-authenticated genera (n=%d) ===\n",
            nrow(dmg_genus_auth_summary)))
print(as.data.frame(dmg_genus_auth_summary))

# write_csv(dmg_genus_auth_summary,
#           file.path(out_tab, "Genus_damage_authenticated_summary.csv"))

# =============================================================================
# PART 15 — FIGURE: Per-environment boxplot, damage-authenticated genera only
# =============================================================================
# Uses damage_genus_all (read-weighted per sample×genus, already built in PART 12)
# Restrict to genera passing the damage authentication criterion above.

auth_genera_p18 <- dmg_genus_auth_summary$genus

# Exclude kitome and implausible genera (reuse flags from genus_dmg_summary if
# present; otherwise derive from excl_genera_kitome and the known implausible TaxID)
if (exists("genus_dmg_summary")) {
  excl_genus_flags <- genus_dmg_summary %>%
    filter(in_kitome | biologically_implausible) %>%
    pull(genus)
} else {
  excl_genus_flags <- excl_genera_kitome   # vector already defined upstream
}

plot_auth_genera <- setdiff(auth_genera_p18, excl_genus_flags)

cat(sprintf("\nDamage-auth genera for plotting (kitome/implausible excluded): %d\n",
            length(plot_auth_genera)))
# Damage-auth genera for plotting (kitome/implausible excluded): 79

plot_dmg_auth <- damage_genus_all %>%
  filter(genus %in% plot_auth_genera,
         !is.na(ct_p1_wmean),
         !is.na(EnvironmentCombined))

# Genus order: by phylum then descending median C→T
genus_order_auth <- plot_dmg_auth %>%
  left_join(
    dmg_genus_auth_summary %>% select(genus, phylum),
    by = "genus"
  ) %>%
  group_by(phylum.x, genus) %>%
  summarise(med = median(ct_p1_wmean, na.rm = TRUE), .groups = "drop") %>%
  arrange(phylum.x, desc(med)) %>%
  pull(genus)

plot_dmg_auth <- plot_dmg_auth %>%
  left_join(dmg_genus_auth_summary %>% select(genus, phylum), by = "genus") %>%
  mutate(genus_f = factor(genus, levels = genus_order_auth))

# Alternating phylum shading blocks
phylum_blocks_auth <- plot_dmg_auth %>%
  distinct(genus, phylum.x) %>%
  mutate(genus = factor(genus, levels = genus_order_auth)) %>%
  arrange(genus) %>%
  mutate(x_pos = as.integer(genus)) %>%
  group_by(phylum.x) %>%
  summarise(
    xmin  = min(x_pos) - 0.5,
    xmax  = max(x_pos) + 0.5,
    shade = cur_group_id() %% 2 == 0,
    .groups = "drop"
  )

# =============================================================================
# PART 16 — FIGURE: 5′ C→T vs 3′ G→A scatter, damage-authenticated genera
# =============================================================================
# Per-taxid scatter; one point = one sample×taxid pair within an auth genus.
# Color by environment, shape by authentication pass/fail.

# --- Build depth-normalised metadata ----------------------------------------
# Join depth_norm onto scatter_data_auth via sample
# meta_ord must have: sample, Site_clean, depth_mid_cm

meta_depth_norm <- meta_ord %>%                      # or meta_use — whichever has depth_mid_cm
  group_by(Site_clean) %>%
  mutate(
    depth_min_site = min(depth_mid_cm,  na.rm = TRUE),
    depth_max_site = max(depth_mid_cm,  na.rm = TRUE),
    depth_norm     = (depth_mid_cm - depth_min_site) /
      (depth_max_site - depth_min_site)
    # 0 = shallowest (most recent), 1 = deepest (oldest) within site
  ) %>%
  ungroup() %>%
  select(sample, Site_clean, depth_mid_cm, depth_norm)

scatter_data_auth <- auth_taxid_p17 %>%
  filter(genus %in% plot_auth_genera,
         !is.na(ct_5p_pos1), !is.na(ga_3p_pos1),
         !is.na(EnvironmentCombined)) %>%
  left_join(meta_depth_norm, by = "sample")

# Samples with no depth info (Marine/Freshwater) will have NA depth_norm —
# they will be plotted as grey NAs if you set na.value in the scale.
# Separate them so the gradient is not polluted by non-Transient samples.
scatter_transient <- scatter_data_auth %>%
  filter(EnvironmentCombined == "Transient", !is.na(depth_norm))

scatter_other <- scatter_data_auth %>%
  filter(EnvironmentCombined != "Transient" | is.na(depth_norm))

p_ct_ga_depth <- ggplot() +
  
  # Threshold lines
  geom_abline(slope = 1, intercept = 0,
              colour = "grey75", linetype = "dashed", linewidth = 0.35) +
  geom_vline(xintercept = 0.05, colour = "#F4A582",
             linetype = "dotted", linewidth = 0.45) +
  geom_hline(yintercept = 0.03, colour = "#F4A582",
             linetype = "dotted", linewidth = 0.45) +
  annotate("text", x = 0.051, y = 0.001,
           label  = "ct \u22655%", hjust = 0, size = 2.5,
           colour = "#D55E00", fontface = "italic") +
  annotate("text", x = 0.001, y = 0.031,
           label  = "ga \u22653%", hjust = 0, size = 2.5,
           colour = "#D55E00", fontface = "italic") +
  
  # ── Layer 1: non-Transient points — discrete fill scale ──────────────────
  geom_point(
    data   = scatter_other,
    aes(x = ct_5p_pos1, y = ga_3p_pos1,
        fill  = EnvironmentCombined,
        shape = Site_clean.x),
    colour = "grey40", size = 1.8, alpha = 0.45, stroke = 0.3
  ) +
  scale_fill_manual(
    values = cols_env,
    name   = "Environment\n(non-Transient)",
    guide  = guide_legend(
      override.aes = list(shape = 21, colour = "grey40", size = 2.5),
      order = 2
    )
  ) +
  
  # ── Reset fill scale before the continuous gradient ───────────────────────
  ggnewscale::new_scale_fill() +
  
  # ── Layer 2: Transient points — continuous depth gradient ─────────────────
  geom_point(
    data   = scatter_transient,
    aes(x     = ct_5p_pos1,
        y     = ga_3p_pos1,
        fill  = depth_norm,
        shape = Site_clean.x),
    colour = "black", size = 2.5, alpha = 0.85, stroke = 0.45
  ) +
  scale_fill_gradientn(
    colours  = c("#fde0dd", "#fa9fb5", "#c51b8a", "#49006a"),
    na.value = "grey70",
    name     = "Norm. depth\n(within site)",
    limits   = c(0, 1),
    breaks   = c(0, 0.5, 1),
    labels   = c("shallow", "mid", "deep"),
    guide    = guide_colorbar(barheight  = 4, barwidth = 0.8,
                              title.position = "top",
                              order = 1)
  ) +
  
  # ── Shared shape scale (applies to both layers) ───────────────────────────
  scale_shape_manual(
    values = c(J1 = 21, J3 = 24, J4 = 22),
    name   = "Site"
  ) +
  scale_x_continuous(
    labels = scales::percent_format(accuracy = 1),
    limits = c(0, NA),
    expand = expansion(mult = c(0.02, 0.05))
  ) +
  scale_y_continuous(
    labels = scales::percent_format(accuracy = 1),
    limits = c(0, NA),
    expand = expansion(mult = c(0.02, 0.05))
  ) +
  
  theme_dmg +
  theme(
    axis.text.x    = element_text(angle = 0, hjust = 0.5, size = 12),
    axis.text.y    = element_text(size = 12),
    legend.box     = "vertical",
    legend.spacing = unit(0.2, "cm")
  ) +
  labs(
    title    = "5\u2032 C\u2192T vs 3\u2032 G\u2192A \u2014 damage-auth genera",
    subtitle = sprintf(
      "n=%d genera; Transient points coloured by within-site normalised depth (0=shallow, 1=deep).\nOther environments in grey. Shape = site. Dotted = ct\u22655%%, ga\u22653%% thresholds.",
      length(plot_auth_genera)
    ),
    x = "5\u2032 C\u2192T (position 1)",
    y = "3\u2032 G\u2192A (position 1)"
  )

save_panel(p_ct_ga_depth,
           file.path("FigS_damage_auth_ct_ga_depth"),
           w = 5.5, h = 5.0)

# =============================================================================
# PART 18 — FIGURE: Horizontal strip + boxplot, top damage-auth genera by
#           median C→T (read-weighted genus aggregate)
# =============================================================================
# Mirrors pDam_C from the old script but restricted to auth genera.
# Uses damage_genus_all (already weighted, one row per sample×genus).

strip_auth <- damage_genus_all %>%
  filter(genus %in% plot_auth_genera,
         domain %in% c("Bacteria", "Archaea"),
         !is.na(ct_p1_wmean),
         !is.na(EnvironmentCombined))

# Genus median → order (top = highest)
genus_med_auth <- strip_auth %>%
  group_by(genus) %>%
  summarise(
    median_ct  = median(ct_p1_wmean, na.rm = TRUE),
    n_samples  = n(),
    auth_level = case_when(
      median_ct >= 0.10 ~ "High (>=10%)",
      median_ct >= 0.05 ~ "Moderate (5-10%)",
      TRUE              ~ "Low (<5%)"
    ),
    auth_level = factor(auth_level,
                        levels = c("High (>=10%)", "Moderate (5-10%)", "Low (<5%)")),
    .groups    = "drop"
  ) %>%
  arrange(desc(median_ct))

strip_auth <- strip_auth %>%
  left_join(genus_med_auth %>% select(genus, auth_level), by = "genus") %>%
  mutate(genus_f = factor(genus, levels = rev(genus_med_auth$genus)))  # top = highest on y

# y-axis face: bold if in focal_genera
y_levels <- levels(strip_auth$genus_f)
y_face_auth <- if_else(y_levels %in% focal_genera, "bold.italic", "italic")

p_strip_auth <- ggplot(strip_auth,
                       aes(y = genus_f, x = ct_p1_wmean)) +
  geom_vline(xintercept = 0.05, linetype = "dotted",
             colour = "#F4A582", linewidth = 0.45) +
  geom_vline(xintercept = 0.10, linetype = "dashed",
             colour = "#B2182B", linewidth = 0.45) +
  geom_boxplot(
    aes(group = genus_f, fill = auth_level),
    width         = 0.55,
    colour        = "grey25",
    linewidth     = 0.35,
    alpha         = 0.25,
    outlier.shape = NA,
    show.legend   = FALSE
  ) +
  geom_jitter(
    aes(fill = auth_level),
    height = 0.18, width  = 0,
    alpha  = 0.65,
    size   = 1.5,
    pch    = 21,
    colour = "black",
    stroke = 0.4
  ) +
  scale_fill_manual(values = auth_cols, name = "Auth. level", drop = FALSE) +
  scale_x_continuous(
    labels = scales::percent_format(accuracy = 1),
    breaks = seq(0, 0.50, 0.10),
    expand = expansion(mult = c(0.02, 0.05))
  ) +
  coord_cartesian(xlim = c(0, 0.50), clip = "on") +
  labs(
    title   = "5\u2032 C\u2192T per genus \u2014 damage-authenticated genera only",
    subtitle = sprintf(
      "n=%d genera; each dot = one sample\u00d7genus pair (read-weighted mean).\nBold = depth-correlated focal genus. Thresholds: 5%% (dotted), 10%% (dashed).",
      nrow(genus_med_auth)
    ),
    x       = "5\u2032 C\u2192T frequency (position 1, read-weighted mean)",
    y       = NULL,
    caption = sprintf(
      "n = %d sample\u00d7genus pairs. Kitome and biologically implausible genera excluded.",
      nrow(strip_auth)
    )
  ) +
  theme_dmg +
  theme(
    axis.text.y        = element_text(size = 12, face = y_face_auth),
    axis.text.x        = element_text(size = 12, angle = 0, hjust = 0.5),
    panel.grid.major.y = element_line(colour = "grey95", linewidth = 0.3),
    panel.grid.major.x = element_blank(),
    panel.border       = element_rect(colour = "grey70", fill = NA,
                                      linewidth = 0.4),
    legend.position    = "right"
  )

save_panel(p_strip_auth,
           file.path("FigS_damage_auth_genera_strip"),
           w = 7.5,
           h = max(4, 0.32 * nrow(genus_med_auth)))


# =============================================================================
# PART 21 — Steps 9–10: Separate Tier 1 and Tier 2 dbRDA figures
# =============================================================================

# --- Helper: build centroids + arrows from a scores data frame --------------
build_centroids <- function(scr_df, env_order) {
  cent <- scr_df %>%
    mutate(EnvironmentCombined = factor(EnvironmentCombined, levels = env_order)) %>%
    group_by(EnvironmentCombined) %>%
    summarise(CAP1 = mean(CAP1), CAP2 = mean(CAP2), n = n(), .groups = "drop") %>%
    arrange(match(EnvironmentCombined, env_order))
  
  arrows <- cent %>%
    mutate(CAP1_end = lead(CAP1), CAP2_end = lead(CAP2)) %>%
    filter(!is.na(CAP1_end))
  
  list(cent = cent, arrows = arrows)
}

make_dbrda_panel <- function(scr_df, pct, tier_label,
                             r2_env, r2_depth, p_env, p_depth,
                             n_genera) {
  
  # Guard: disambiguate suffixed depth_norm columns from repeated joins
  if ("depth_norm.x" %in% names(scr_df) && !"depth_norm" %in% names(scr_df)) {
    scr_df <- scr_df %>% rename(depth_norm = depth_norm.x)
    warning("make_dbrda_panel: renamed depth_norm.x → depth_norm")
  }
  stopifnot("depth_norm" %in% names(scr_df))
  
  geo         <- build_centroids(scr_df, env_order)
  cent        <- geo$cent
  cent_arrows <- geo$arrows
  
  ggplot(scr_df, aes(CAP1, CAP2)) +
    geom_hline(yintercept = 0, colour = "grey85", linewidth = 0.25) +
    geom_vline(xintercept = 0, colour = "grey85", linewidth = 0.25) +
    stat_ellipse(
      aes(group  = EnvironmentCombined,
          colour = EnvironmentCombined),
      type = "t", level = 0.95,
      linewidth = 0.7, linetype = "dashed",
      alpha = 0.7, show.legend = FALSE
    ) +
    geom_point(
      aes(shape = Site_clean, fill = depth_norm),
      size = 2.2, colour = "grey15", stroke = 0.5
    ) +
    geom_point(
      data        = cent,
      aes(x = CAP1, y = CAP2, colour = EnvironmentCombined),
      inherit.aes = FALSE,
      shape = 3, size = 4.5, stroke = 2.2, show.legend = FALSE
    ) +
    geom_segment(
      data        = cent_arrows,
      aes(x = CAP1, y = CAP2, xend = CAP1_end, yend = CAP2_end),
      inherit.aes = FALSE,
      colour = "white", linewidth = 2.8, lineend = "round",
      arrow = arrow(length = unit(0.28, "cm"), type = "closed", ends = "last")
    ) +
    geom_segment(
      data        = cent_arrows,
      aes(x = CAP1, y = CAP2, xend = CAP1_end, yend = CAP2_end,
          colour = EnvironmentCombined),
      inherit.aes = FALSE,
      linewidth = 1.4, lineend = "round",
      arrow = arrow(length = unit(0.22, "cm"), type = "closed", ends = "last")
    ) +
    ggrepel::geom_label_repel(
      data        = cent,
      aes(x      = CAP1, y = CAP2,
          label  = paste0(EnvironmentCombined, "\n(n=", n, ")"),
          colour = EnvironmentCombined),
      inherit.aes   = FALSE,
      size = 3.0, fontface = "bold",
      fill = alpha("white", 0.85), label.size = 0.2,
      box.padding = 0.6, label.padding = unit(0.15, "cm"),
      show.legend = FALSE
    ) +
    scale_colour_manual(
      values = cols_env, name = "Environment",
      guide  = guide_legend(
        override.aes = list(shape = NA, linetype = "dashed", linewidth = 0.8),
        order = 2
      )
    ) +
    scale_shape_manual(
      values = c(J1 = 21, J3 = 24, J4 = 22), name = "Site",
      guide  = guide_legend(
        override.aes = list(fill = "grey70", colour = "black", size = 2.5),
        order = 3
      )
    ) +
    depth_fill_scale() +
    labs(
      x = paste0("dbRDA1 (", pct[1], "%)"),
      y = paste0("dbRDA2 (", pct[2], "%)")
    ) +
    theme_fig1 +
    theme(
      legend.position  = "none",
      legend.box       = "vertical",
      legend.spacing.y = unit(0.2, "cm"),
      plot.subtitle    = element_text(size = 8, colour = "grey35")
    )
}


# =============================================================================
# Damage-authenticated genus dbRDA (Panel A style, matches Fig 2A layout)
# auth_genera derived from Supplementary Table S9 (species-level damage flags,
# aggregated to genus: "authenticated in >=1 sample").
# =============================================================================
suppressPackageStartupMessages({ library(dplyr); library(readr); library(vegan); library(tibble) })

stopifnot(exists("X_counts"), exists("meta_mod"), exists("env_order"),
          exists("cols_env"), exists("theme_fig1"), exists("save_panel"),
          exists("depth_fill_scale"))

# ---- 1. Derive authenticated genus list from S9 -----------------------------
s10 <- read.csv("Supplementary_Tables_1/Supplementary_Table_S10.csv")
# [OPEN — see caveat above]: genus counts as authenticated if damage_authenticated
# is TRUE in >=1 sample-species row. Change min_samples_pass to tighten this.
min_samples_pass <- 1

auth_genera <- s10 %>%
  group_by(genus) %>%
  summarise(n_pass = sum(damage_authenticated, na.rm = TRUE), .groups = "drop") %>%
  filter(n_pass >= min_samples_pass) %>%
  pull(genus)

cat(sprintf("Authenticated genera from S10: %d (threshold: pass in >=%d sample)\n",
            length(auth_genera), min_samples_pass))

X_counts <- readRDS(file = file.path(out_rds, "prok_genus_x_counts.rds"))

# ---- 2. Restrict existing 158-genus count matrix to authenticated genera ----
auth_genera_in_X <- intersect(colnames(X_counts), auth_genera)
# saveRDS(
#   auth_genera_in_X,
#   file = file.path(out_rds, "prok_auth_genera_in_X.rds")
# )

cat(sprintf("Auth genera present in X_counts (158-genus screening set): %d / %d\n",
            length(auth_genera_in_X), length(auth_genera)))
stopifnot(length(auth_genera_in_X) > 0)

X_counts_auth <- X_counts[, auth_genera_in_X, drop = FALSE]
libsize_auth  <- rowSums(X_counts_auth)

zero_lib <- names(libsize_auth)[libsize_auth == 0]
if (length(zero_lib) > 0)
  cat(sprintf("WARNING: %d samples have zero reads among auth genera, dropped: %s\n",
              length(zero_lib), paste(zero_lib, collapse = ", ")))

X_rel_auth <- sweep(X_counts_auth, 1, ifelse(libsize_auth == 0, 1, libsize_auth), "/")

# saveRDS(
#   X_counts_auth,
#   file = file.path(out_rds, "prok_genus_x_counts_auth.rds")
# )

# saveRDS(
#   X_rel_auth,
#   file = file.path(out_rds, "prok_genus_x_rel_auth.rds")
# )

# ---- 3. Prevalence filter + aligned metadata (matches PART 23 exactly) ------
prev_auth <- colSums(X_rel_auth > 0)
auth_rel  <- X_rel_auth[, prev_auth >= 3, drop = FALSE]
cat(sprintf("After prevalence filter (>=3 samples): %d genera retained\n", ncol(auth_rel)))

meta_auth <- meta_mod %>%
  filter(sample %in% rownames(auth_rel), !sample %in% zero_lib) %>%
  arrange(match(sample, rownames(auth_rel)))
auth_rel <- auth_rel[meta_auth$sample, , drop = FALSE]
stopifnot(identical(rownames(auth_rel), meta_auth$sample))

meta_auth %>% count(EnvironmentCombined) %>% print()   # confirm vs. target: Marine=4, Transient=24, Freshwater=9

# ---- 4. dbRDA (auth genera) --------------------------------------------------
D_bc_auth <- vegdist(auth_rel, method = "bray")
stopifnot(identical(labels(D_bc_auth), meta_auth$sample))

set.seed(1)
cap_auth       <- capscale(D_bc_auth ~ EnvironmentCombined + depth_mid_cm + Condition(Site_clean),
                           data = meta_auth, sqrt.dist = TRUE)
cap_overall_auth <- anova(cap_auth, permutations = 9999)
cap_terms_auth   <- anova(cap_auth, by = "terms", permutations = 9999)

r2_env_auth   <- cap_terms_auth["EnvironmentCombined", "SumOfSqs"] / cap_auth$tot.chi
r2_depth_auth <- cap_terms_auth["depth_mid_cm",        "SumOfSqs"] / cap_auth$tot.chi

cat(sprintf("Environment R2: %.3f (%.1f%%)  Depth R2: %.3f (%.1f%%)\n",
            r2_env_auth, r2_env_auth*100, r2_depth_auth, r2_depth_auth*100))

# ---- 5. Panel A plot (reuses your existing dbRDA panel machinery) ----------
site_sc <- scores(cap_auth, display = "sites", choices = 1:2)
colnames(site_sc) <- c("CAP1", "CAP2")

scr_auth <- as.data.frame(site_sc) %>%
  rownames_to_column("sample") %>%
  left_join(meta_auth, by = "sample") %>%
  mutate(EnvironmentCombined = factor(EnvironmentCombined, levels = env_order))

stopifnot(!anyNA(scr_auth$depth_norm))   # depth_norm must already be on meta_mod

eig_auth <- eigenvals(cap_auth, model = "constrained")
pct_auth <- round(100 * eig_auth[1:2] / sum(eig_auth), 1)

pA_auth <- make_dbrda_panel(
  scr_df   = scr_auth,
  pct      = pct_auth,
  tier_label = sprintf("Damage-authenticated: %d genera", ncol(auth_rel)),
  r2_env   = r2_env_auth,   r2_depth = r2_depth_auth,
  p_env    = cap_terms_auth["EnvironmentCombined", "Pr(>F)"],
  p_depth  = cap_terms_auth["depth_mid_cm", "Pr(>F)"],
  n_genera = ncol(auth_rel)
)

save_panel(pA_auth, "Fig2A_dbRDA_damageAuth", w = 3.5, h = 3)

# =============================================================================
# Authenticated genus community analyses
# =============================================================================

stopifnot(exists("X_rel_auth"), exists("meta_mod"), exists("auth_genera_in_X"))

# ---- Prevalence filter + alignment (carried from your PART 23 header) -------
prev_auth <- colSums(X_rel_auth > 0)
auth_rel  <- X_rel_auth[, prev_auth >= 3, drop = FALSE]
cat(sprintf("After prevalence filter (>=3 samples): %d genera retained\n", ncol(auth_rel)))

meta_auth <- meta_mod %>%
  filter(sample %in% rownames(auth_rel)) %>%
  arrange(match(sample, rownames(auth_rel)))
stopifnot(identical(rownames(auth_rel), meta_auth$sample))

auth_hell    <- decostand(auth_rel, "hellinger")          # for dbRDA only
bc_full_auth <- as.matrix(vegdist(auth_rel, method = "bray"))   # ALL distance work
env_order    <- c("Marine", "Transient", "Freshwater")

# ---- Helper: report BOTH p-value conventions --------------------------------
perm_pvals <- function(perm_r, obs_r) {
  c(
    p_two_sided = mean(abs(perm_r) >= abs(obs_r)),            # sediment/MAG style
    p_one_sided = (sum(perm_r >= obs_r) + 1) / (length(perm_r) + 1)  # KO style
  )
}

# =============================================================================
# S6a — Partial dbRDA (all samples): BC ~ Environment + depth | Site
# =============================================================================
D_bc_auth <- vegdist(auth_rel, method = "bray")
stopifnot(identical(labels(D_bc_auth), meta_auth$sample))

set.seed(1)
cap_auth  <- capscale(D_bc_auth ~ EnvironmentCombined + depth_mid_cm + Condition(Site_clean),
                      data = meta_auth, sqrt.dist = TRUE)
cap_overall_auth <- anova(cap_auth, permutations = 9999)
cap_terms_auth   <- anova(cap_auth, by = "terms", permutations = 9999)
cap_axis_auth    <- anova(cap_auth, by = "axis",  permutations = 9999)

r2_env_auth   <- cap_terms_auth["EnvironmentCombined", "SumOfSqs"] / cap_auth$tot.chi
r2_depth_auth <- cap_terms_auth["depth_mid_cm",        "SumOfSqs"] / cap_auth$tot.chi

cat("\n== S6a Auth-genus partial dbRDA ==\n")
print(cap_terms_auth)
cat(sprintf("Environment R2: %.3f (%.1f%%)\nDepth       R2: %.3f (%.1f%%)\n",
            r2_env_auth, r2_env_auth*100, r2_depth_auth, r2_depth_auth*100))

write_csv(as.data.frame(cap_overall_auth) %>% rownames_to_column("term"),
          file.path(TAB_DIR, "S10a_auth_dbRDA_overall.csv"))
write_csv(as.data.frame(cap_terms_auth)   %>% rownames_to_column("term"),
          file.path(TAB_DIR, "S10a_auth_dbRDA_terms.csv"))
write_csv(as.data.frame(cap_axis_auth)    %>% rownames_to_column("axis"),
          file.path(TAB_DIR, "S10a_auth_dbRDA_axis.csv"))

# =============================================================================
# S6b — PERMANOVA within Transient (depth + Site, by = "terms")
# =============================================================================
trans_auth <- meta_auth %>% filter(EnvironmentCombined == "Transient")

set.seed(1)
perm_trans_auth <- adonis2(
  vegdist(auth_rel[trans_auth$sample, , drop = FALSE], method = "bray") ~
    depth_mid_cm + Site_clean,
  data = trans_auth, permutations = 9999, by = "terms"
)

set.seed(42)
perm_trans_auth_margin <- adonis2(
  vegdist(auth_rel[trans_auth$sample, , drop = FALSE], method = "bray") ~
    depth_mid_cm + Site_clean,
  data = trans_auth, permutations = 9999, by = "margin"
)
print(perm_trans_auth_margin)
cat("\n== S6b Auth PERMANOVA (Transient) ==\n"); print(perm_trans_auth)
cat(sprintf("R2(depth)=%.3f p=%.4f | R2(site)=%.3f p=%.4f\n",
            perm_trans_auth["depth_mid_cm","R2"], perm_trans_auth["depth_mid_cm","Pr(>F)"],
            perm_trans_auth["Site_clean","R2"],   perm_trans_auth["Site_clean","Pr(>F)"]))
write_csv(as.data.frame(perm_trans_auth) %>% rownames_to_column("term"),
          file.path(TAB_DIR, "S10b_auth_PERMANOVA_Transient.csv"))

# =============================================================================
# S6c — Within-site stratified Mantel (depth shuffled within site blocks)
# =============================================================================
sites_vec_auth <- unique(trans_auth$Site_clean)

within_site_pairs_auth <- do.call(rbind, lapply(sites_vec_auth, function(s) {
  samp_s <- trans_auth$sample[trans_auth$Site_clean == s]
  if (length(samp_s) < 2) return(NULL)
  idx <- combn(seq_along(samp_s), 2)
  s1  <- samp_s[idx[1, ]]; s2 <- samp_s[idx[2, ]]
  data.frame(
    site       = s, s1 = s1, s2 = s2,
    bc_dist    = mapply(function(a, b) bc_full_auth[a, b], s1, s2),
    depth_dist = abs(trans_auth$depth_mid_cm[match(s1, trans_auth$sample)] -
                       trans_auth$depth_mid_cm[match(s2, trans_auth$sample)]),
    stringsAsFactors = FALSE
  )
}))
cat(sprintf("\n== S6c Auth within-site pairs: %d ==\n", nrow(within_site_pairs_auth)))
print(within_site_pairs_auth %>% count(site))

obs_r_auth <- cor(within_site_pairs_auth$depth_dist,
                  within_site_pairs_auth$bc_dist, method = "spearman")

set.seed(1)
n_perm <- 9999
perm_r_auth <- replicate(n_perm, {
  pd <- ave(within_site_pairs_auth$depth_dist, within_site_pairs_auth$site,
            FUN = function(x) sample(x))
  cor(pd, within_site_pairs_auth$bc_dist, method = "spearman")
})
pv_auth <- perm_pvals(perm_r_auth, obs_r_auth)

cat(sprintf("Observed Spearman r: %.4f\n  p (two-sided)= %.4f\n  p (one-sided +1)= %.4f\n",
            obs_r_auth, pv_auth["p_two_sided"], pv_auth["p_one_sided"]))

write_csv(
  tibble(test = "within_site_stratified_mantel_AUTH",
         r = obs_r_auth,
         p_two_sided = pv_auth["p_two_sided"],
         p_one_sided = pv_auth["p_one_sided"],
         permutations = n_perm, n_pairs = nrow(within_site_pairs_auth),
         note = "depth permuted within site blocks; BC on auth_rel"),
  file.path(TAB_DIR, "S10c_auth_Mantel_withinSite_stratified.csv")
)

# =============================================================================
# S6d — Per-site Spearman (depth-dist vs BC-dist)
# =============================================================================
site_cors_auth <- within_site_pairs_auth %>%
  group_by(site) %>%
  summarise(
    n_pairs    = n(),
    r_spearman = cor(depth_dist, bc_dist, method = "spearman"),
    p_value    = tryCatch(cor.test(depth_dist, bc_dist, method = "spearman",
                                   exact = FALSE)$p.value, error = function(e) NA_real_),
    .groups = "drop"
  )
cat("\n== S6d Auth per-site Spearman ==\n"); print(as.data.frame(site_cors_auth), digits = 3)
write_csv(site_cors_auth, file.path(TAB_DIR, "S10d_auth_Mantel_withinSite_perSite.csv"))

# =============================================================================
# S6e — Centroid succession: within-site mean BC to Marine / Freshwater refs
# =============================================================================
get_refs <- function(env_label, site_val) {
  meta_auth$sample[meta_auth$EnvironmentCombined == env_label &
                     meta_auth$Site_clean == site_val]
}

dist_corrected_auth <- lapply(seq_len(nrow(trans_auth)), function(i) {
  s    <- trans_auth$sample[i]; site <- as.character(trans_auth$Site_clean[i])
  rm <- get_refs("Marine", site);     d_mar <- if (length(rm)) mean(bc_full_auth[s, rm]) else NA_real_
  rf <- get_refs("Freshwater", site); d_fw  <- if (length(rf)) mean(bc_full_auth[s, rf]) else NA_real_
  mar_frac <- if (!is.na(d_mar) && !is.na(d_fw)) (1 - d_mar) / ((1 - d_mar) + (1 - d_fw)) else NA_real_
  data.frame(sample = s, Site_clean = site, depth_mid_cm = trans_auth$depth_mid_cm[i],
             mean_bc_marine = round(d_mar,3), mean_bc_fresh = round(d_fw,3),
             marine_fraction = round(mar_frac,3), has_marine_ref = !is.na(d_mar))
}) %>% bind_rows()

corrected_site_cor_auth <- dist_corrected_auth %>%
  filter(has_marine_ref) %>%
  group_by(Site_clean) %>%
  summarise(
    n            = n(),
    rho_mar_frac = suppressWarnings(cor(marine_fraction, depth_mid_cm, method="spearman", use="complete.obs")),
    p_mar_frac   = suppressWarnings(cor.test(marine_fraction, depth_mid_cm, method="spearman", exact=FALSE)$p.value),
    rho_fresh    = suppressWarnings(cor(mean_bc_fresh, depth_mid_cm, method="spearman", use="complete.obs")),
    p_fresh      = suppressWarnings(cor.test(mean_bc_fresh, depth_mid_cm, method="spearman", exact=FALSE)$p.value),
    .groups = "drop"
  )
cat("\n== S6e Auth centroid succession (within-site) ==\n")
print(as.data.frame(corrected_site_cor_auth))

# J1 fallback: no Marine reference -> FW distance vs depth only
j1_auth <- dist_corrected_auth %>% filter(Site_clean == "J1")
ct_j1_auth <- if (nrow(j1_auth) >= 3)
  suppressWarnings(cor.test(j1_auth$mean_bc_fresh, j1_auth$depth_mid_cm,
                            method = "spearman", exact = FALSE)) else NULL
if (!is.null(ct_j1_auth))
  cat(sprintf("J1 FW dist vs depth: rho=%.3f, p=%.4f (n=%d)\n",
              ct_j1_auth$estimate, ct_j1_auth$p.value, nrow(j1_auth)))

write_csv(dist_corrected_auth,      file.path(TAB_DIR, "S10e_auth_DistToCentroids.csv"))
write_csv(corrected_site_cor_auth,  file.path(TAB_DIR, "S10e_auth_CentroidCorrelation_withinSite.csv"))



