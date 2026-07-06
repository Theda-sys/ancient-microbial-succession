# =============================================================================
# top1_authenticated_phylogentetic.R
# =============================================================================

# ---- 0. Packages ------------------------------------------------------------
pkgs <- c("dplyr","tidyr","tibble","readr","ggplot2","scales",
          "ggrepel","pROC","RColorBrewer","viridisLite")
invisible(lapply(pkgs, function(p) {
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p, quiet = TRUE)
  library(p, character.only = TRUE)
}))

# ---- 1. Data ------------------------------------------------------------
base_dir <- normalizePath("~/Documents/UiO/Stickelbacks", mustWork = TRUE)
out_fig  <- "/Users/tubartol/Documents/UiO/Stickelbacks/manuscript_final/figures" 
out_tab  <- "/Users/tubartol/Documents/UiO/Stickelbacks/manuscript_final/tabels"
out_rds  <- "/Users/tubartol/Documents/UiO/Stickelbacks/manuscript_final/dataframes"


annot_species_top1 <- read.csv(file.path(out_tab,"annot_species_top1.csv"))
evenness_core <- read.csv(file.path(out_tab,"evenness_core.csv"))
damage_annotated <- read.csv(file.path(out_tab,"DamageProfiler_annotated_all.csv"))


# Taxids that passed both criteria at the species level
dual_auth_taxids <- annot_species_top1 %>%
  filter(auth_status == "Damage + Coverage") %>%
  pull(taxid) %>%
  as.character()

cat(sprintf("Dual-authenticated taxids: %d\n", length(dual_auth_taxids)))
print(annot_species_top1 %>%
        filter(auth_status == "Damage + Coverage") %>%
        select(genus, species, taxid, median_ct, median_ga))

# Per-sample pairs: require BOTH coverage and damage to pass individually
dual_auth_pairs <- evenness_core %>%
  mutate(taxid = as.character(TaxID)) %>%
  filter(taxid %in% dual_auth_taxids,
         BreadthOfCover >= TIERS$medium$breadth,
         MeanCoverage   >= TIERS$medium$cov) %>%
  inner_join(
    damage_annotated %>%
      mutate(taxid = as.character(taxid)) %>%
      filter(taxid %in% dual_auth_taxids,
             ct_5p_pos1 >= THRESH_CT,
             ga_3p_pos1 >= THRESH_GA) %>%
      select(sample, taxid, ct_5p_pos1, ga_3p_pos1,
             ct_5p_p13, ga_3p_p13),
    by = c("Sample" = "sample", "taxid")
  ) 


dual_auth_pairs <- dual_auth_pairs %>% 
  left_join(
    meta_ord %>%
      select(depth_mid_cm, depth_norm, sample),
    by = c("sample")
  )

annot_species_top1$taxid <- as.character(annot_species_top1$taxid)

dual_auth_pairs <- dual_auth_pairs %>%
  left_join(
    annot_species_top1 %>%
      select(taxid, short_label),
    by = "taxid"
  ) %>%
  transmute(
    sample              = Sample,
    taxid               = taxid,
    genus               = genus,
    species             = species,
    Site_clean          = Site_clean,
    EnvironmentCombined = EnvironmentCombined,
    depth_mid_cm        = depth_mid_cm,
    depth_norm          = depth_norm,
    breadth             = round(BreadthOfCover, 3),
    mean_coverage       = round(MeanCoverage,   2),
    ct_5p_pos1          = round(ct_5p_pos1,     3),
    ga_3p_pos1          = round(ga_3p_pos1,     3),
    ct_5p_p13           = round(ct_5p_p13,      3),
    ga_3p_p13           = round(ga_3p_p13,      3)
  ) %>%
  arrange(genus, species, EnvironmentCombined, depth_mid_cm)

cat(sprintf("\nDual-authenticated sample × taxon pairs: %d\n", nrow(dual_auth_pairs)))
cat(sprintf("Unique samples: %d | Unique taxa: %d | Unique genera: %d\n",
            n_distinct(dual_auth_pairs$sample),
            n_distinct(dual_auth_pairs$taxid),
            n_distinct(dual_auth_pairs$genus)))

# Breakdown by environment and genus
cat("\n=== Pairs by genus × environment ===\n")
dual_auth_pairs %>%
  count(genus, species, EnvironmentCombined) %>%
  pivot_wider(names_from = EnvironmentCombined,
              values_from = n, values_fill = 0L) %>%
  print()

# Save
write_csv(dual_auth_pairs,
          file.path(out_tab, "TableS_dual_auth_sample_taxon_pairs.csv"))

# =============================================================================
# Write sample lists for phylogenetic analysis (per genus)
# =============================================================================
# If running locally, write to a local path and rsync to cluster
LOCAL_LIST_DIR   <- "/Users/tubartol/Documents/UiO/Stickelbacks/manuscript_final/phylo_sample_lists"

# One file per genus — iterate so adding more genera later costs nothing
dual_auth_pairs %>%
  group_by(genus) %>%
  group_walk(function(df, grp) {
    
    genus_id <- grp$genus
    samples  <- sort(unique(df$sample))
    
    # Diagnostics before writing
    cat(sprintf("\n=== %s ===\n", genus_id))
    cat(sprintf("  %d unique samples\n", length(samples)))
    df %>%
      count(EnvironmentCombined, Site_clean, name = "n_pairs") %>%
      arrange(EnvironmentCombined, Site_clean) %>%
      { cat("  Environment × site breakdown:\n"); print(.) }
    
    fname <- file.path(LOCAL_LIST_DIR,
                       sprintf("%s_v2_samples.txt",
                               str_to_lower(genus_id)))
    writeLines(samples, fname)
    cat(sprintf("  Written: %s\n", fname))
  })

# Verify Chlorobium specifically
chloro_samples <- dual_auth_pairs %>%
  filter(genus == "Chlorobium") %>%
  distinct(sample) %>%
  arrange(sample) %>%
  pull(sample)

cat(sprintf("\nChlorobium sample list (%d samples):\n", length(chloro_samples)))
print(chloro_samples)

callable_df <- read_tsv(
  file.path("/Users/tubartol/Documents/UiO/Stickelbacks/manuscript_final/phylo_sample_lists/chlorobium/callable_sites_v2.txt"),
  col_names = c("sample", "callable_sites", "total_bp")
)

callable_df <- callable_df %>%
  arrange(desc(callable_sites))

print(callable_df)

cat(sprintf(
  "\nSamples with >=1000 callable sites: %d / %d\n",
  sum(callable_df$callable_sites >= 1000, na.rm = TRUE),
  nrow(callable_df)
))



# ─── 1. Paths ─────────────────────────────────────────────────────────────
TREE_RAW  <- "/Users/tubartol/Documents/UiO/Stickelbacks/manuscript_final/phylo_sample_lists/chlorobium/Phylo/5-align/Chlorobium_core_with_ancients_keepCHLO.contree"
TREE_ANN  <- "/Users/tubartol/Documents/UiO/Stickelbacks/manuscript_final/phylo_sample_lists/chlorobium/Phylo/5-align/Chlorobium_core_with_ancients_keepCHLO_annotated.contree"
LSTINFO   <- "/Users/tubartol/Documents/UiO/Stickelbacks/manuscript_final/phylo_sample_lists/chlorobium/Phylo/LSTINFO-Chlorobium_assemblies_clean.lst"

# ─── 2. Read tree (raw) and identify ancients / moderns ───────────────────
tr <- read.tree(TREE_RAW)

ancients <- grep("^SRR", tr$tip.label, value = TRUE)
modern   <- grep("^CHLO\\.0526\\.0000", tr$tip.label, value = TRUE)

cat("Tree tips:\n")
print(tr$tip.label)
cat(sprintf("\nAncients (n=%d): %s\n", length(ancients), paste(ancients, collapse = ", ")))
cat(sprintf("Moderns  (n=%d): %s\n", length(modern),   paste(modern,   collapse = ", ")))

meta_ord <- read_csv2("/Users/tubartol/Documents/UiO/Stickelbacks/manuscript_final/tabels/meta_ord.csv")

# ─── 3. CHLO -> accession mapping ────────────────────────────────────────
chlo_map_raw <- read.table(
  LSTINFO,
  header = FALSE,
  stringsAsFactors = FALSE
)
chlo_map <- chlo_map_raw[, 1:2]
names(chlo_map) <- c("chlo_id", "accession_raw")

chlo_map <- chlo_map %>%
  mutate(accession_clean = sub("\\.fna$", "", basename(accession_raw)))

# chloro_ingroup must exist: accession_clean, ncbi_organism_name, ...
stopifnot(exists("chloro_ingroup"))

# Then in 02_compMap_phylogentics.R, replace the stopifnot with a real load:
chloro_ingroup  <- readRDS("/Users/tubartol/Documents/UiO/Stickelbacks/manuscript_final/dataframes/chloro_ingroup.rds")
chloro_outgroup <- readRDS("/Users/tubartol/Documents/UiO/Stickelbacks/manuscript_final/dataframes/chloro_outgroup.rds")
stopifnot(exists("chloro_ingroup"))

chlo_annot <- chlo_map %>%
  left_join(chloro_ingroup, by = "accession_clean") %>%
  mutate(
    nice_label = str_trim(paste0(
      accession_clean, " | ",
      ncbi_organism_name, " | ",
      ncbi_isolation_source, " | ",
      ncbi_country
    ))
  )

chlo_annot_in_tree <- chlo_annot %>%
  filter(chlo_id %in% modern)



# ─── 4. Rename CHLO tips to nice labels ──────────────────────────────────
tr_renamed <- tr
for (i in seq_len(nrow(chlo_annot_in_tree))) {
  old <- chlo_annot_in_tree$chlo_id[i]
  new <- chlo_annot_in_tree$nice_label[i]
  tr_renamed$tip.label[tr_renamed$tip.label == old] <- new
}

# Check: no CHLO.0526.0000* labels remain
stopifnot(length(grep("^CHLO\\.0526\\.0000", tr_renamed$tip.label)) == 0)

write.tree(tr_renamed, file = TREE_ANN)

# ─── 5. Distances ancients → moderns ─────────────────────────────────────
d <- cophenetic(tr_renamed)

ancients <- grep("^SRR", tr_renamed$tip.label, value = TRUE)
modern_labels <- setdiff(tr_renamed$tip.label, ancients)  # nice labels

dist_to_modern <- do.call(rbind, lapply(ancients, function(s) {
  dd <- d[s, modern_labels, drop = FALSE]
  nn <- colnames(dd)[which.min(dd)]
  data.frame(
    sample          = s,
    closest_modern  = nn,
    dist_to_closest = dd[1, nn]
  )
})) %>% as_tibble()

label_to_chlo <- chlo_annot_in_tree %>%
  select(chlo_id, nice_label)

dist_to_modern <- dist_to_modern %>%
  left_join(label_to_chlo, by = c("closest_modern" = "nice_label"))

cat("\nAncient → closest modern:\n")
print(dist_to_modern[order(dist_to_modern$dist_to_closest), ], digits = 4)

# ─── 6. chloro_meta with Environment, Site, depth, callable_sites ────────
# Use ancients actually present in the tree
chloro_meta <- meta_ord %>%
  filter(sample %in% ancients) %>%
  select(sample, EnvironmentCombined, Site_clean, depth_mid_cm) %>%
  left_join(
    data.frame(
      sample = c("SRR27753740","SRR27753744","SRR27759082","SRR27759084",
                 "SRR27759086","SRR27774818","SRR27774819","SRR27789065",
                 "SRR27789066","SRR27789067","SRR27862435","SRR27862436",
                 "SRR27869079","SRR27869080","SRR27876588","SRR27876591",
                 "SRR27886000","SRR27887344","SRR27919854","SRR27927196"),
      callable_sites = c(249297,2730,7306,8987,2101,6761,6054,86520,
                         48341,3602,105610,98236,30580,1503,10881,2794,
                         118569,7102,3133,3436)
    ),
    by = "sample"
  ) %>%
  left_join(dist_to_modern, by = "sample") %>%
  arrange(desc(callable_sites))

cat("\nchloro_meta (ancients with env, site, depth, callable_sites):\n")
print(chloro_meta)

# ─── 7. Re-read annotated tree and compute anc–anc distances ─────────────
tr <- read.tree(TREE_ANN)

ancients <- grep("^SRR", tr$tip.label, value = TRUE)
modern   <- setdiff(tr$tip.label, ancients)

d <- cophenetic(tr)
anc_d <- d[ancients, ancients]
cat("\nAncient × Ancient patristic distance matrix (rounded):\n")
print(round(anc_d, 4))

# ─── 8. Build tip_meta with site + depth ──────────────────────────────────
tip_meta <- data.frame(tip = tr$tip.label, stringsAsFactors = FALSE) %>%
  mutate(
    is_ancient = grepl("^SRR", tip),
    sample     = ifelse(is_ancient, tip, NA_character_)
  ) %>%
  left_join(
    chloro_meta %>%
      select(sample,
             EnvironmentCombined,
             Site_clean,
             depth_mid_cm,
             callable_sites),
    by = "sample"
  ) %>%
  mutate(
    accession = ifelse(
      is_ancient, NA_character_,
      str_trim(str_split_fixed(tip, "\\|", 4)[, 1])
    ),
    organism  = ifelse(
      is_ancient, NA_character_,
      str_trim(str_split_fixed(tip, "\\|", 4)[, 2])
    ),
    isolation = ifelse(
      is_ancient, NA_character_,
      str_trim(str_split_fixed(tip, "\\|", 4)[, 3])
    ),
    country   = ifelse(
      is_ancient, NA_character_,
      str_trim(str_split_fixed(tip, "\\|", 4)[, 4])
    ),
    ref_name  = ifelse(
      is_ancient, NA_character_,
      paste0(organism, " (", isolation, ")")
    )
  ) %>%
  mutate(
    accession = ifelse(
      is_ancient, NA_character_,
      accession |> str_replace_all("_$", "") |> str_replace_all("_", " ")
    ),
    organism = ifelse(
      is_ancient, NA_character_,
      organism  |> str_replace_all("^_", "") |> str_replace_all("_$", "") |> str_replace_all("_", " ")
    ),
    isolation = ifelse(
      is_ancient, NA_character_,
      isolation |> str_replace_all("^_", "") |> str_replace_all("_$", "") |> str_replace_all("_", " ")
    ),
    country = ifelse(
      is_ancient, NA_character_,
      country   |> str_replace_all("^_", "") |> str_replace_all("_$", "") |> str_replace_all("_", " ")
    ),
    ref_name = ifelse(
      is_ancient, NA_character_,
      paste0(organism, " (", isolation, ")")
    ),
    # Ancient label: sample | site | depth
    ancient_label = ifelse(
      is_ancient,
      paste0(
        sample,
        ifelse(!is.na(Site_clean), paste0(" | ", Site_clean), ""),
        ifelse(!is.na(depth_mid_cm), paste0(" | ", depth_mid_cm, " cm"), "")
      ),
      NA_character_
    )
  )

# Ensure same order as tr$tip.label
tip_meta <- tip_meta[match(tr$tip.label, tip_meta$tip), ]

# ─── 9. Base ape plot with site+depth in labels ──────────────────────────
env_levels <- levels(chloro_meta$EnvironmentCombined)
env_cols   <- setNames(brewer.pal(length(env_levels), "Set1"), env_levels)

tip_cols <- ifelse(
  tip_meta$is_ancient,
  env_cols[as.character(tip_meta$EnvironmentCombined)],
  "black"
)

size_base <- 0.8
anc_sizes <- ifelse(
  tip_meta$is_ancient & !is.na(tip_meta$callable_sites),
  size_base * rescale(log10(tip_meta$callable_sites + 1), to = c(0.5, 2)),
  size_base * 0.6
)

plot(tr, cex = 0.001, no.margin = TRUE)

tiplabels(
  pch = ifelse(tip_meta$is_ancient, 16, 1),
  col = tip_cols,
  cex = anc_sizes
)

modern_idx <- which(!tip_meta$is_ancient)
tiplabels(
  text = tip_meta$ref_name[modern_idx],
  tip  = modern_idx,
  adj  = c(0, 0.5),
  frame = "none",
  cex   = 0.6
)

anc_idx <- which(tip_meta$is_ancient)
tiplabels(
  text = tip_meta$ancient_label[anc_idx],
  tip  = anc_idx,
  adj  = c(0, 0.5),
  frame = "none",
  cex   = 0.6
)

legend("topleft",
       legend = env_levels,
       col    = env_cols[env_levels],
       pch    = 16,
       bty    = "n",
       cex    = 0.7,
       title  = "Ancient environment")

# ─── 10. Distance distributions (anc–anc vs anc–modern) ──────────────────
anc_pair <- as.numeric(anc_d[upper.tri(anc_d)])
cat("\nAncient–ancient distance summary:\n")
print(summary(anc_pair))
cat("\nAncient–modern distance summary:\n")
print(summary(chloro_meta$dist_to_closest[!is.na(chloro_meta$dist_to_closest)]))

ancients <- colnames(anc_d)

anc_anc_df <- anc_d %>%
  as.data.frame() %>%
  mutate(sample1 = rownames(.)) %>%
  pivot_longer(
    cols = all_of(ancients),
    names_to = "sample2",
    values_to = "patristic"
  ) %>%
  mutate(
    sample1 = as.character(sample1),
    sample2 = as.character(sample2)
  ) %>%
  filter(sample1 < sample2) %>%
  mutate(type = "ancient–ancient")

anc_mod_df <- chloro_meta %>%
  filter(!is.na(dist_to_closest)) %>%
  transmute(
    sample1   = sample,
    sample2   = closest_modern,
    patristic = dist_to_closest,
    type      = "ancient–modern"
  )

dist_df <- bind_rows(anc_anc_df, anc_mod_df)

write.csv(
  dist_df,
  file = "/Users/tubartol/Documents/UiO/Stickelbacks/manuscript_final/tabels/Chlorobium_ancient_distances.csv",
  row.names = FALSE
)


# ─── 11. ggtree plot with site + depth in labels ─────────────────────────
ann <- tip_meta %>%
  mutate(
    tip_type = ifelse(
      is_ancient, "Ancient Chlorobium",
      "Modern reference"
    ),
    display_label = ifelse(
      is_ancient,
      ancient_label,
      ref_name
    ),
    point_size = ifelse(
      is_ancient & !is.na(callable_sites),
      rescale(log10(callable_sites + 1), to = c(2, 6)),
      1.8
    ),
    tip_color = ifelse(
      is_ancient,
      as.character(EnvironmentCombined),
      "Modern reference"
    )
  )

env_levels <- levels(chloro_meta$EnvironmentCombined)
env_cols   <- setNames(brewer.pal(length(env_levels), "Set1"),
                       env_levels)
tip_type_colors <- c(env_cols, "Modern reference" = "grey30")

p_chloro <- ggtree(tr, size = 0.4, colour = "grey40") %<+% ann +
  geom_tippoint(
    aes(colour = tip_color, size = point_size),
    alpha = 0.9
  ) +
  geom_tiplab(
    aes(label = display_label, colour = tip_color),
    size = 2.7,
    offset = 0.01,
    hjust = 0,
    linesize = 0
  ) +
  scale_colour_manual(
    values = tip_type_colors,
    name   = "Tip type / environment"
  ) +
  scale_size_identity(guide = "none") +
  scale_x_continuous(expand = expansion(mult = c(0.02, 0.55))) +
  geom_treescale(
    fontsize = 2.5,
    linesize = 0.4,
    color    = "grey40"
  ) +
  theme_tree2() +
  theme(
    legend.position = "bottom",
    legend.text  = element_text(size = 9),
    legend.title = element_text(size = 9, face = "bold")
  ) +
  labs(
    title    = "Chlorobium core phylogeny with ancient genomes",
    subtitle = paste0(
      sum(ann$is_ancient), " ancient samples · ",
      sum(!ann$is_ancient), " modern references"
    )
  )

ggsave(
  file.path(out_fig, "tree_Chlorobium_core.svg"),
  p_chloro,
  width = 5,
  height = max(5, Ntip(tr) * 0.35)
)

ggsave(
  file.path(out_fig, "tree_Chlorobium_core.png"),
  p_chloro,
  width  = 5,
  height = max(5, Ntip(tr) * 0.35),
  dpi    = 300
)

# Site-level differences in distance to closest modern
chloro_meta %>%
  group_by(Site_clean) %>%
  summarise(
    n = n(),
    median_dist = median(dist_to_closest),
    min_dist    = min(dist_to_closest),
    max_dist    = max(dist_to_closest)
  )

# Depth as continuous predictor (simple linear fit)
m_depth <- lm(dist_to_closest ~ depth_mid_cm, data = chloro_meta)
summary(m_depth)


ggplot(chloro_meta,
       aes(x = Site_clean, y = dist_to_closest)) +
  geom_point(aes(size = callable_sites)) +
  geom_boxplot(alpha = 0.2, outlier.shape = NA) +
  theme_bw() +
  labs(y = "Patristic distance to CHLO.0526.00002",
       x = "Core (Site_clean)",
       size = "Callable sites")

# 1. Restrict to J1 ancients
j1_samples <- chloro_meta %>%
  filter(Site_clean == "J1") %>%
  pull(sample)

# 2. Extract J1 × J1 distance submatrix
j1_d <- anc_d[j1_samples, j1_samples, drop = FALSE]

# 3. For each J1 sample, compute mean distance to *other* J1 ancients
j1_dist_summary <- as.data.frame(j1_d) %>%
  mutate(sample = rownames(.)) %>%
  pivot_longer(
    cols      = all_of(j1_samples),
    names_to  = "other",
    values_to = "patristic"
  ) %>%
  filter(sample != other) %>%
  group_by(sample) %>%
  summarise(
    mean_dist_to_others = mean(patristic),
    .groups = "drop"
  ) %>%
  left_join(
    chloro_meta %>%
      filter(sample %in% j1_samples) %>%
      select(sample, depth_mid_cm, callable_sites),
    by = "sample"
  )

j1_dist_summary

# # A tibble: 5 × 4
# sample      mean_dist_to_others depth_mid_cm callable_sites
# <chr>                     <dbl>        <dbl>          <dbl>
#   1 SRR27862435              0.0133         790.         105610
# 2 SRR27862436              0.0135         792.          98236
# 3 SRR27869079              0.0135         792.          30580
# 4 SRR27876588              0.0149         794.          10881
# 5 SRR27886000              0.0135         798.         118569

# Normalise depth within J1 (0 = shallowest, 1 = deepest)
j1_dist_summary <- j1_dist_summary %>%
  mutate(
    depth_norm = (depth_mid_cm - min(depth_mid_cm)) /
      (max(depth_mid_cm) - min(depth_mid_cm))
  )

# Simple linear model
m_j1 <- lm(mean_dist_to_others ~ depth_norm, data = j1_dist_summary)
summary(m_j1)

# 1. Long-format ancients×ancients distances with site labels
anc_sites <- chloro_meta %>%
  select(sample, Site_clean)

anc_pair_df <- anc_d %>%
  as.data.frame() %>%
  mutate(sample1 = rownames(.)) %>%
  pivot_longer(
    cols = all_of(colnames(anc_d)),
    names_to  = "sample2",
    values_to = "patristic"
  ) %>%
  mutate(
    sample1 = as.character(sample1),
    sample2 = as.character(sample2)
  ) %>%
  filter(sample1 < sample2) %>%  # upper triangle only
  left_join(anc_sites,  by = c("sample1" = "sample")) %>%
  rename(Site1 = Site_clean) %>%
  left_join(anc_sites,  by = c("sample2" = "sample")) %>%
  rename(Site2 = Site_clean) %>%
  mutate(
    pair_type = ifelse(Site1 == Site2, "within-site", "between-site")
  )

anc_pair_df


anc_pair_df %>%
  group_by(pair_type) %>%
  summarise(
    n_pairs    = n(),
    median_d   = median(patristic),
    min_d      = min(patristic),
    max_d      = max(patristic),
    .groups = "drop"
  )

anc_pair_df$pair_type <- factor(anc_pair_df$pair_type,
                                levels = c("within-site", "between-site"))

m_site <- lm(patristic ~ pair_type, data = anc_pair_df)
summary(m_site)

