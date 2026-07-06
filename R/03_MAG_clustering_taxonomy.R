# =============================================================================
# 04_MAG_clustering_taxonomy.R
# MAG species-level clustering (skani/FastANI) + GTDB taxonomy annotation
# Jøssavannet sedaDNA project
# =============================================================================
# Inputs:
#   combined_all_chunks/skani_matrix.af
#   combined_all_chunks/Tables/bin_name_mapping.tsv
#   combined_all_chunks/gdtb/GTDBTkIQTREE/gtdbtk.bac120.summary.tsv
#   combined_all_chunks/gdtb/GTDBTkIQTREE/gtdbtk.ar53.summary.tsv
#   MAG_authentication_snapshot.rds  (from 03_MAGs_combined.R)
#
# Outputs (Tables/):
#   skani_clusters_95ANI_shortnames.csv
#   skani_clusters_95ANI_long_shortnames.csv
#   gtdb_all_summary.csv
#   prokka_tax_GTDB_classification.csv
#   prokka_26_ancient_MAGsQC_gdtb_tax.tsv
#
# Outputs (Figures/):
#   MAG_ANI_heatmap.png/.svg
#   MAG_taxonomy_overview.png/.svg
# =============================================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(pheatmap)
  library(svglite)
})

# ── Paths ─────────────────────────────────────────────────────────────────────
BASE       <- normalizePath(
  "~/Documents/UiO/Stickelbacks/Sediment_only/MAGs/combined_all_chunks",
  mustWork = TRUE
)
SNAP_FILE  <- file.path("../Tabels_MAGS/combined_qc/combined_all_chunks/MAG_authentication_snapshot.rds")
SKANI_MAT  <- file.path(BASE, "skani_matrix.af")
MAP_FILE   <- file.path(BASE, "Tables/bin_name_mapping.tsv")
GTDB_BAC   <- file.path(BASE, "gdtb/GTDBTkIQTREE/gtdbtk.bac120.summary.tsv")
GTDB_ARC   <- file.path(BASE, "gdtb/GTDBTkIQTREE/gtdbtk.ar53.summary.tsv")
FIG_DIR    <- file.path("../Figures_MAGS/taxonomy/")
TAB_DIR <- file.path("../Tabels_MAGS/taxonomy/")
dir.create(FIG_DIR, showWarnings = FALSE)
dir.create(TAB_DIR, showWarnings = FALSE)

cols_env  <- c(Marine = "#CD5C5C", Transient = "#71797E", Freshwater = "#4682B4")
env_order <- c("Marine", "Transient", "Freshwater")

# ── Load snapshot ─────────────────────────────────────────────────────────────
snap               <- readRDS(SNAP_FILE)
mag_hc_damage     <- read.csv(file.path("../Tabels_MAGS/combined_qc/HC_MAG_final_23_QC.csv"))
mag_full_hc      <- snap$mag_full_hc
ancient_hq         <- snap$ancient_hq
mapping            <- snap$mapping

# ── Short-name lookup ─────────────────────────────────────────────────────────
map_lookup <- setNames(mapping$short, mapping$original)

# ── Override HC set with final 23 CtoT-filtered MAGs ──
HC_FINAL_FILE <- file.path(
  "../Tabels_MAGS/combined_qc/",
  "HC_bin_names_ctot0_final.txt"
)

hc_final_bins <- readLines(HC_FINAL_FILE)

cat("Final HC MAGs (CtoT-0 filtered):", length(hc_final_bins), "\n")

# Restrict MAG tables to the 23 final bins
mag_full_hc <- mag_full_hc %>%
  filter(bin %in% hc_final_bins)


mag_full_hc <- mag_full_hc %>% 
  left_join(mag_hc_damage, by = "bin")

ancient_hq <- ancient_hq %>%
  filter(bin %in% hc_final_bins)

length(unique(mag_full_hc$bin))    # should be 23
length(unique(ancient_hq$bin))     # should be 23
# =============================================================================
# SECTION 1: Read and clean ANI matrix
# =============================================================================

stopifnot(file.exists(SKANI_MAT))
raw_mat    <- read.table(SKANI_MAT, skip = 1, header = FALSE, stringsAsFactors = FALSE)
orig_names <- raw_mat[, 1]
m          <- as.matrix(raw_mat[, -1])
mode(m)    <- "numeric"
rownames(m) <- orig_names
colnames(m) <- orig_names

# Map to short names
rn_base <- sub("\\.fa$", "", basename(rownames(m)))
mapped  <- map_lookup[rn_base]
if (any(is.na(mapped))) {
  # fuzzy fallback
  for (i in which(is.na(mapped))) {
    hits <- mapping$short[
      grepl(rn_base[i], mapping$original, fixed = TRUE) |
        grepl(mapping$original, rn_base[i], fixed = TRUE)
    ]
    if (length(hits) >= 1) mapped[i] <- hits[1]
  }
}
# resolve remaining duplicates
if (any(duplicated(mapped, incomparables = NA))) {
  dups <- names(table(mapped)[table(mapped) > 1])
  for (d in dups) {
    idx <- which(mapped == d)
    mapped[idx] <- paste0(d, "_", seq_along(idx))
  }
}
mapped[is.na(mapped)] <- rn_base[is.na(mapped)]

rownames(m) <- mapped
colnames(m) <- mapped
if (any(is.na(m))) m[is.na(m)] <- t(m)[is.na(m)]
diag(m) <- 100

cat("Full ANI matrix dimensions:", nrow(m), "×", ncol(m), "\n")

hc_short      <- mapping$short[mapping$original %in% hc_final_bins]

hc_short_present <- intersect(hc_short, rownames(m))
cat("HC MAGs expected:", length(hc_short), "\n")
cat("HC MAGs present in ANI matrix:", length(hc_short_present), "\n")

m <- m[hc_short_present, hc_short_present]

saveRDS(m, file.path(TAB_DIR, "fastANI_matrix_shortnames_23HC.rds"))
cat("ANI matrix dimensions after HC subset:", nrow(m), "×", ncol(m), "\n")

# =============================================================================
# SECTION 2: Hierarchical clustering → 95% ANI species-level clusters
# =============================================================================
# ── FIXED: symmetrize before clustering ──────────────────────────────────────

# Step 1: symmetrize using max of both directions.
# Rationale: if 98.65% of genome B is contained in genome A at ≥95% identity,
# they belong to the same species cluster regardless of A's additional content.
# Using pmax is conservative: it only promotes clustering, never breaks it.
m_sym <- pmax(m, t(m))

# Step 2: for pairs where BOTH directions are 0 (below skani detection, ~83%),
# keep as 0. pmax(0, 0) = 0, so this is already handled correctly.

# Step 3: ensure diagonal is 100
diag(m_sym) <- 100

# Verify symmetry
stopifnot(isSymmetric(m_sym))

# Spot-check the problematic pair
cat("After symmetrisation — .001 vs .744.3:",
    round(m_sym["MaxBin2.SRR27753740.001",
                "MetaBAT2.SRR27753744.3"], 2), "\n")
# Expected: 98.65 — they now correctly cluster together

# ── Clustering on the symmetrized matrix ─────────────────────────────────────
dist_mat    <- as.dist(100 - m_sym)   # distance = 100 - ANI
hc_clust    <- hclust(dist_mat, method = "average")
clusters_95 <- cutree(hc_clust, h = 5)  # h = 5 → 95% ANI threshold

cluster_long <- tibble(
  genome_short = names(clusters_95),
  cluster      = clusters_95
)

cluster_wide <- cluster_long %>%
  group_by(cluster) %>%
  summarise(
    n       = n(),
    genomes = paste(genome_short, collapse = "; "),
    .groups = "drop"
  ) %>%
  arrange(desc(n))

cat("\nTotal MAGs:", nrow(cluster_long), "\n")
cat("Species-level clusters (≥95% ANI):", nrow(cluster_wide), "\n")
cat("Multi-MAG clusters:\n")
cluster_wide %>% filter(n > 1) %>% print()

# Cluster 1:  UBA8941 .740.001 + .744.3     → both from J4, same organism
# Cluster 14: Methanoregula .869079.16 + .876588.5 → recovered from J1 + J3

# ── Save symmetrized matrix ───────────────────────────────────────────────────
saveRDS(m_sym, file.path(TAB_DIR, "skani_matrix_symmetrized_23HC.rds"))
write_csv(cluster_long, file.path(TAB_DIR, "skani_clusters_95ANI_long_shortnames.csv"))
write_csv(cluster_wide, file.path(TAB_DIR, "skani_clusters_95ANI_shortnames.csv"))

# ── Fixed heatmap ─────────────────────────────────────────────────────────────
clust_order <- cluster_long %>% arrange(cluster) %>% pull(genome_short)
m_ord       <- m_sym[clust_order, clust_order]

# Build annotation data.frame
env_annot <- mag_full_hc %>%
  mutate(short = mapping$short[match(bin, mapping$original)]) %>%
  distinct(short, EnvironmentCombined) %>%
  mutate(EnvironmentCombined = factor(EnvironmentCombined, levels = env_order)) %>%
  as.data.frame()
rownames(env_annot) <- env_annot$short
env_annot$short <- NULL
env_annot <- env_annot[rownames(m_ord), , drop = FALSE]

# Build annotation colors
ann_colors <- list(
  EnvironmentCombined = cols_env
)

# svglite::svglite(file.path(FIG_DIR, "MAG_ANI_heatmap.svg"), width = 9, height = 8)
pheatmap::pheatmap(
  m_ord,
  cluster_rows      = hc_clust,
  cluster_cols      = hc_clust,
  annotation_row    = env_annot,
  annotation_colors = ann_colors,
  color             = colorRampPalette(hcl.colors(10, "BluYl"))(100),
  breaks            = seq(0, 100, length.out = 101),
  fontsize_row      = 7, fontsize_col = 7,
  angle_col         = 45,
  main              = "Pairwise ANI (%) among 23 HC ancient MAGs\n(symmetrized by max; clustered at 95% = species level)"
)


# skani/FastANI: pairwise nucleotide ANI among your MAGs only, using a hard ≥95% cutoff.

# GTDB: amino-acid marker gene phylogeny + RED / taxonomy, including lots of external reference genomes, with species labels that may not correspond to ≥95% ANI within your small set.

# Of the 23 HC ancient MAGs, 21 represented unique species-level lineages (≥95% ANI threshold). Two organisms were recovered from multiple samples: a UBA8941 (Bathyarchaeia, TCS64) MAG from two J4 Marine samples, and a Methanoregula MAG from sites J1 and J3.
# The fact that 19 out of 21 lineages are singletons (no duplicate recovery across samples) tells you your sediment community was highly diverse and spatially structured — that is a real ecological result, not a failure of your analysis.

# =============================================================================
# SECTION 4: GTDB taxonomy parsing
# =============================================================================
parse_gtdb <- function(path, domain_label) {
  if (!file.exists(path)) { message("Not found: ", path); return(NULL) }
  df <- read_tsv(path, show_col_types = FALSE, na = c("", "NA", "N/A"))
  message(domain_label, ": ", nrow(df), " MAGs")
  
  df %>%
    select(
      user_genome, classification, red_value, msa_percent,
      any_of(c("closest_placement_reference", "closest_placement_ani",
               "closest_placement_af", "pplacer_taxonomy",
               "classification_method", "warnings"))
    ) %>%
    mutate(
      domain = domain_label,
      bin    = user_genome,
      # parse taxonomy ranks
      gtdb_phylum  = str_extract(classification, "p__[^;]+") %>% str_remove("^p__") %>% na_if(""),
      gtdb_class   = str_extract(classification, "c__[^;]+") %>% str_remove("^c__") %>% na_if(""),
      gtdb_order   = str_extract(classification, "o__[^;]+") %>% str_remove("^o__") %>% na_if(""),
      gtdb_family  = str_extract(classification, "f__[^;]+") %>% str_remove("^f__") %>% na_if(""),
      gtdb_genus   = str_extract(classification, "g__[^;]+") %>% str_remove("^g__") %>% na_if(""),
      gtdb_species = str_extract(classification, "s__[^;]+") %>% str_remove("^s__") %>% na_if(""),
      # novelty from RED value
      red_rank = case_when(
        red_value >= 0.95 ~ "Species",
        red_value >= 0.90 ~ "Genus",
        red_value >= 0.82 ~ "Family",
        red_value >= 0.75 ~ "Order",
        red_value >= 0.65 ~ "Class",
        !is.na(red_value) ~ "Phylum",
        TRUE              ~ "Unknown"
      ),
      red_rank = factor(red_rank, levels = c(
        "Species","Genus","Family","Order","Class","Phylum","Unknown"
      )),
      # closest reference ANI
      ani_to_ref = suppressWarnings(as.numeric(closest_placement_ani))
    )
}

gtdb_bac <- parse_gtdb(GTDB_BAC, "Bacteria")
gtdb_arc <- parse_gtdb(GTDB_ARC, "Archaea")
gtdb_all <- bind_rows(gtdb_bac, gtdb_arc)

# Restrict to HC MAGs (long names)
gtdb_hc <- gtdb_all %>%
  filter(user_genome %in% hc_final_bins)
write_csv(gtdb_all %>% select(-bin), file.path(TAB_DIR, "gtdb_all_summary.csv"))
message("Saved gtdb_all_summary.csv")

cat("\n── GTDB RED rank breakdown ──\n")
print(table(gtdb_hc$red_rank))
cat("\n── Domain breakdown ──\n")
print(table(gtdb_hc$domain))
cat("\n── Phylum breakdown ──\n")
print(sort(table(gtdb_hc$gtdb_phylum), decreasing = TRUE))

# GTDB RED/gtdb_species counts (9 species‑novel, 5 genus‑novel, etc.) reflect novelty vs the GTDB reference, not clustering within your 23 MAGs
gtdb_hc %>%
  filter(red_rank == "Unknown") %>%
  select(bin, classification, red_value, classification_method, warnings)
# RED-based novelty bins exclude 2 HC MAGs for which GTDB‑Tk did not report a RED value; these genomes are still included in all other GTDB summaries.


gtdb_red_df <- gtdb_hc %>%
  filter(!is.na(red_value))    # drop the 2 with no RED

p_red <- gtdb_red_df %>%
  count(red_rank) %>%
  ggplot(aes(x = red_rank, y = n, fill = red_rank)) +
  geom_col() +
  scale_fill_brewer(type = "qual", palette = "Set2") +
  labs(x = "RED novelty bin", y = "Number of HC MAGs") +
  theme_bw()
# “RED-based novelty counts exclude two HC MAGs for which GTDB‑Tk did not report a RED value; these genomes are included in all other analyses.

p_phylum <- gtdb_hc %>%
  count(gtdb_phylum, domain) %>%
  ggplot(aes(x = reorder(gtdb_phylum, n), y = n, fill = domain)) +
  geom_col(position = "stack") +
  coord_flip() +
  labs(x = "GTDB phylum", y = "Number of HC MAGs") +
  theme_bw()
# We summarised GTDB‑Tk assignments for the 23 HC MAGs by domain, phylum, and RED value. RED values were discretised into broad novelty bins (Species/Genus/Family/etc.) using custom cutoffs and are used only descriptively.”

# Plotting damage for the two “no RED” MAGs
no_red_bins <- gtdb_hc %>%
  filter(is.na(red_value)) %>%
  pull(bin)

damage_df <- mag_full_hc %>%
  filter(bin %in% no_red_bins) %>%
  select(bin, EnvironmentCombined, CtoT0_mean, CtoT0_sd)

ggplot(damage_df,
       aes(x = bin, y = CtoT0_mean, fill = EnvironmentCombined)) +
  geom_col() +
  geom_errorbar(
    aes(ymin = pmax(CtoT0_mean - CtoT0_sd, 0),
        ymax = CtoT0_mean + CtoT0_sd),
    width = 0.2
  ) +
  coord_flip() +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1)) +
  labs(
    x = NULL,
    y = "5′ C→T at position 1 (mean ± SD)",
    title = "Terminal C→T damage for HC MAGs without GTDB RED values"
  ) +
  theme_bw()
# =============================================================================
# SECTION 5: Build prokka taxonomy table (for Prokka --genus --species flags)
# =============================================================================
# Prokka taxonomy helper
# What the code does
# 
# Takes GTDB‑Tk results for the 23 HC MAGs (gtdb_hc) and constructs conservative genus/species labels (prokka_genus, prokka_species) based on GTDB taxonomy plus ANI and alignment fraction to the closest reference.
# 
# Writes this as prokka_tax_GTDB_classification23.csv so you can drive Prokka like:
prokka_tax <- gtdb_hc %>%
  select(bin, domain, classification, red_value, red_rank,
         gtdb_phylum, gtdb_class, gtdb_order, gtdb_family,
         gtdb_genus, gtdb_species, ani_to_ref,
         any_of(c("closest_placement_af", "msa_percent"))) %>%
  mutate(
    has_genus   = !is.na(gtdb_genus) & gtdb_genus != "",
    has_species = !is.na(gtdb_species) & gtdb_species != "" &
      !str_detect(gtdb_species, " sp\\b"),
    af_num      = suppressWarnings(as.numeric(
      if ("closest_placement_af" %in% names(.)) closest_placement_af else NA_character_
    )),
    close_ref_ok  = !is.na(ani_to_ref) & ani_to_ref >= 95 &
      !is.na(af_num) & af_num >= 0.3,
    prokka_genus   = if_else(has_genus, gtdb_genus, "Unknown"),
    prokka_species = case_when(
      has_species & close_ref_ok ~ gtdb_species,
      has_genus                  ~ "sp",
      TRUE                       ~ "sp"
    ),
    prokka_note = case_when(
      has_species & close_ref_ok ~ "genus+species (ANI/AF ok)",
      has_genus                  ~ "genus only (species unsafe or missing)",
      TRUE                       ~ "no confident genus; using Unknown.sp"
    )
  )

write_csv(prokka_tax, file.path(TAB_DIR, "prokka_tax_GTDB_classification23.csv"))


# =============================================================================
# SECTION 6: Join taxonomy to HC MAG metadata
# =============================================================================

mag_hc_tax <- mag_full_hc %>%
  left_join(prokka_tax %>% select(bin, domain, gtdb_phylum, gtdb_class,
                                  gtdb_order, gtdb_family, gtdb_genus,
                                  gtdb_species, red_value, red_rank,
                                  ani_to_ref, prokka_genus, prokka_species,
                                  prokka_note),
            by = "bin") 
cluster_long$bin_short <- cluster_long$genome_short

mag_hc_tax$bin_short <- sub(
  "^MEGAHIT-(.*)Refined-(SRR[0-9]+)_\\2\\.",
  "\\1.\\2.",
  mag_hc_tax$bin
)


mag_hc_tax <- mag_hc_tax %>% 
  left_join(cluster_long,
            by = "bin_short" )

mag_hc_tax$genome_short <- NULL

write_tsv(mag_hc_tax, file.path(TAB_DIR, "prokka_23_ancient_MAGsQC_gdtb_tax.tsv"))


# =============================================================================
# SECTION 7: Taxonomy overview bar plot
# =============================================================================

phylum_env <- mag_hc_tax %>%
  filter(!is.na(gtdb_genus)) %>%
  count(gtdb_phylum, EnvironmentCombined) %>%
  mutate(
    EnvironmentCombined = factor(EnvironmentCombined, levels = env_order),
    gtdb_phylum = fct_reorder(gtdb_phylum, n, .fun = sum)
  )

p_tax <- ggplot(phylum_env,
                aes(x = n, y = gtdb_phylum, fill = EnvironmentCombined)) +
  geom_col(colour = "grey20", linewidth = 0.3) +
  scale_fill_manual(values = cols_env, name = "Environment") +
  scale_x_continuous(breaks = scales::pretty_breaks(n = 4)) +
  labs(
    x = "Number of HC MAGs",
    y = NULL,
    title = "Phylum-level taxonomy of 26 HC ancient MAGs",
    subtitle = "GTDB-Tk classification"
  ) +
  theme_bw(base_size = 11) +
  theme(
    panel.grid.major.y = element_blank(),
    axis.text.y        = element_text(face = "italic", size = 9),
    legend.position    = "right"
  )

# ggsave(file.path(FIG_DIR, "MAG_taxonomy_phylum.svg"), p_tax, width = 5, height = 4)
# ggsave(file.path(FIG_DIR, "MAG_taxonomy_phylum.png"), p_tax, width = 5, height = 4, dpi = 300)


# =============================================================================
# SECTION 8: RDS snapshot
# =============================================================================
OU_DIR <- "../Tabels_MAGS/taxonomy/"
dir.create(OU_DIR, showWarnings = FALSE)

saveRDS(
  list(
    ani_matrix    = m,
    cluster_long  = cluster_long,
    cluster_wide  = cluster_wide,
    gtdb_all      = gtdb_all,
    prokka_tax    = prokka_tax,
    mag_hc_tax    = mag_hc_tax
  ),
  file.path(OU_DIR, "MAG_clustering_taxonomy_snapshot.rds")
)
message("Script 04 complete.")
