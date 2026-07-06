library(ape)
library(dplyr)
library(stringr)

## 1. Read existing tree with ancients + CHLO.0526.*
tr <- read.tree("/Users/tubartol/Documents/UiO/Stickelbacks/manuscript_final/phylo_sample_lists/chlorobium/Phylo/5-align/Chlorobium_core_with_ancients_keepCHLO.contree")

## 2. Ancients and moderns (CHLO tips)

ancients <- grep("^SRR", tr$tip.label, value = TRUE)
modern   <- grep("^CHLO\\.0526\\.0000", tr$tip.label, value = TRUE)

## 3. CHLO -> accession mapping from LSTINFO

chlo_map_raw <- read.table(
  "/Users/tubartol/Documents/UiO/Stickelbacks/manuscript_final/phylo_sample_lists/chlorobium/Phylo/LSTINFO-Chlorobium_assemblies_clean.lst",
  header = FALSE, stringsAsFactors = FALSE
)

chlo_map <- chlo_map_raw[, 1:2]
names(chlo_map) <- c("chlo_id", "accession_raw")

chlo_map <- chlo_map %>%
  mutate(accession_clean = sub("\\.fna$", "", basename(accession_raw)))

## 4. Join to your NCBI metadata to get nice labels
# chloro_ingroup is already in your session
# columns: accession_clean, ncbi_organism_name, ncbi_isolation_source, ncbi_country, gtdb_taxonomy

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

# Keep only rows where chlo_id actually appears in this tree
chlo_annot_in_tree <- chlo_annot %>%
  filter(chlo_id %in% modern)

chlo_annot_in_tree %>%
  select(chlo_id, nice_label)

## 5. Rename ALL modern tips using a one-to-one mapping
tr_renamed <- tr

for (i in seq_len(nrow(chlo_annot_in_tree))) {
  old <- chlo_annot_in_tree$chlo_id[i]
  new <- chlo_annot_in_tree$nice_label[i]
  tr_renamed$tip.label[tr_renamed$tip.label == old] <- new
}

# Quick check: all CHLO.* replaced by nice labels
grep("^CHLO\\.0526\\.0000", tr_renamed$tip.label, value = TRUE)
# should be character(0)
modern_labels <- setdiff(tr_renamed$tip.label, ancients)
modern_labels

## 6. Save annotated tree
# write.tree(
#   tr_renamed,
#   file = "/Users/tubartol/Documents/UiO/Stickelbacks/manuscript_final/phylo_sample_lists/chlorobium/Phylo/Chlorobium_core_with_ancients_keepCHLO_annotated.contree"
# )

## 7. Distances ancients -> each modern tip, and closest modern
d <- cophenetic(tr_renamed)

ancients <- grep("^SRR", tr_renamed$tip.label, value = TRUE)
modern_labels <- setdiff(tr_renamed$tip.label, ancients)  # now the nice labels

dist_to_modern <- do.call(rbind, lapply(ancients, function(s) {
  dd <- d[s, modern_labels, drop = FALSE]
  nn <- colnames(dd)[which.min(dd)]
  data.frame(
    sample          = s,
    closest_modern  = nn,
    dist_to_closest = dd[1, nn]
  )
}))

rownames(dist_to_modern) <- NULL

## 8. Optionally, recover the underlying chlo_id for each closest modern

# Map nice_label back to chlo_id
label_to_chlo <- chlo_annot_in_tree %>%
  select(chlo_id, nice_label)

dist_to_modern <- dist_to_modern %>%
  left_join(label_to_chlo, by = c("closest_modern" = "nice_label"))

## 9. Join with your chloro_meta (depth, environment, callable sites)

chloro_meta <- meta_ord %>%
  filter(sample %in% c(
    "SRR27753740","SRR27753744","SRR27759082","SRR27759084",
    "SRR27759086","SRR27774818","SRR27774819","SRR27789065",
    "SRR27789066","SRR27789067","SRR27862435","SRR27862436",
    "SRR27869079","SRR27869080","SRR27876588","SRR27876591",
    "SRR27886000","SRR27887344","SRR27919854","SRR27927196"
  )) %>%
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

chloro_meta


tr <- read.tree("/Users/tubartol/Documents/UiO/Stickelbacks/manuscript_final/phylo_sample_lists/chlorobium/Phylo/5-align/Chlorobium_core_with_ancients_keepCHLO_annotated.contree")

# Identify ancients and moderns from the annotated tree
ancients <- grep("^SRR", tr$tip.label, value = TRUE)
modern   <- setdiff(tr$tip.label, ancients)

# Patristic distance matrix
d <- cophenetic(tr)

# Distances among ancients only
anc_d <- d[ancients, ancients]
round(anc_d, 4)
# round(anc_d, 4)
# SRR27886000 SRR27876588 SRR27789065 SRR27869079 SRR27789066 SRR27862435 SRR27862436 SRR27753740
# SRR27886000      0.0000      0.0150      0.0141      0.0132      0.0135      0.0129      0.0128      0.0111
# SRR27876588      0.0150      0.0000      0.0158      0.0149      0.0152      0.0146      0.0150      0.0133
# SRR27789065      0.0141      0.0158      0.0000      0.0124      0.0143      0.0137      0.0141      0.0125
# SRR27869079      0.0132      0.0149      0.0124      0.0000      0.0134      0.0128      0.0133      0.0116
# SRR27789066      0.0135      0.0152      0.0143      0.0134      0.0000      0.0102      0.0135      0.0118
# SRR27862435      0.0129      0.0146      0.0137      0.0128      0.0102      0.0000      0.0130      0.0113
# SRR27862436      0.0128      0.0150      0.0141      0.0133      0.0135      0.0130      0.0000      0.0105
# SRR27753740      0.0111      0.0133      0.0125      0.0116      0.0118      0.0113      0.0105      0.0000

# 2.1 Start from tip labels
tip_meta <- data.frame(tip = tr$tip.label, stringsAsFactors = FALSE)

# 2.2 Mark which are ancients
tip_meta <- tip_meta %>%
  mutate(
    is_ancient = grepl("^SRR", tip),
    sample     = ifelse(is_ancient, tip, NA_character_)
  )

# 2.3 Merge ancient metadata from your chloro_meta
tip_meta <- tip_meta %>%
  left_join(
    chloro_meta %>%
      select(sample,
             EnvironmentCombined,
             Site_clean,
             depth_mid_cm,
             callable_sites),
    by = "sample"
  )

# 2.4 For modern tips, parse nice_label into components
# (accession | organism | isolation | country)
tip_meta <- tip_meta %>%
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
  )


tip_meta <- tip_meta %>%
  mutate(
    # Clean modern metadata: remove leading/trailing underscores and replace internal underscores with spaces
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
    )
  )

tip_meta

# Make sure tip_meta rows are in the same order as tr$tip.label
tip_meta <- tip_meta[match(tr$tip.label, tip_meta$tip), ]

# Colors by environment (for ancients only)
env_levels <- levels(chloro_meta$EnvironmentCombined)
env_cols   <- setNames(brewer.pal(length(env_levels), "Set1"), env_levels)

tip_cols <- ifelse(
  tip_meta$is_ancient,
  env_cols[as.character(tip_meta$EnvironmentCombined)],
  "black"
)

# Sizes: ancients scaled by callable_sites, moderns fixed
size_base <- 0.8
anc_sizes <- ifelse(
  tip_meta$is_ancient & !is.na(tip_meta$callable_sites),
  size_base * rescale(log10(tip_meta$callable_sites + 1), to = c(0.5, 2)),
  size_base * 0.6
)

# Basic tree layout
plot(tr, cex = 0.001, no.margin = TRUE)  # tiny default labels just to layout

# Tip symbols
tiplabels(
  pch = ifelse(tip_meta$is_ancient, 16, 1),
  col = tip_cols,
  cex = anc_sizes
)

# Modern labels (short ref_name)
modern_idx <- which(!tip_meta$is_ancient)
tiplabels(
  text = tip_meta$ref_name[modern_idx],
  tip  = modern_idx,
  adj  = c(0, 0.5),
  frame = "none",
  cex   = 0.6
)

# Optional legend for environments
legend("topleft",
       legend = env_levels,
       col    = env_cols[env_levels],
       pch    = 16,
       bty    = "n",
       cex    = 0.7,
       title  = "Ancient environment")


# Upper triangular ancient–ancient distances
anc_pair <- as.numeric(anc_d[upper.tri(anc_d)])

summary(anc_pair)
summary(chloro_meta$dist_to_closest[!is.na(chloro_meta$dist_to_closest)])

## 1.1 Ancient–ancient distances (upper triangle, long format)
ancients <- colnames(anc_d)

anc_anc_df <- anc_d %>%
  as.data.frame() %>%
  mutate(sample1 = rownames(.)) %>%
  pivot_longer(
    cols = all_of(ancients),
    names_to = "sample2",
    values_to = "patristic"
  ) %>%
  filter(sample1 < sample2) %>%  # keep each pair once
  mutate(type = "ancient–ancient")

## 1.2 Ancient–modern distances (closest modern already in chloro_meta)

anc_mod_df <- chloro_meta %>%
  filter(!is.na(dist_to_closest)) %>%
  transmute(
    sample1   = sample,
    sample2   = closest_modern,
    patristic = dist_to_closest,
    type      = "ancient–modern"
  )

## 1.3 Combine for plotting

dist_df <- bind_rows(anc_anc_df, anc_mod_df)

# write.csv(
#   dist_df,
#   file.path(out_tab, "Chlorobium_ancient_distances.csv",
#   row.names = FALSE
# ))

sdt <- ggplot(dist_df, aes(x = type, y = patristic, fill = type)) +
  geom_boxplot(width = 0.35, outlier.shape = 21, alpha = 0.6) +
  scale_fill_manual(
    values = c("ancient–ancient" = "#1b9e77",
               "ancient–modern" = "#d95f02"),
    guide = "none"
  ) +
  scale_x_discrete(expand = expansion(mult = c(0.3, 0.3))) +
  labs(x = NULL, y = "Patristic distance") +
  theme_bw(base_size = 12) +
  theme(
    panel.grid.major.x = element_line(colour = "grey92", linewidth = 0.3),
    panel.grid.major.y = element_line(colour = "grey92", linewidth = 0.3),
    panel.grid.minor   = element_blank(),
    axis.text.x        = element_text(angle = 45, hjust = 1, size = 12),
    axis.text.y        = element_text(size = 12),
    legend.position    = "none",
    strip.background   = element_rect(fill = "grey95"),
    plot.title         = element_text(face = "bold", size = 12),
    plot.subtitle      = element_text(size = 10, colour = "grey40")
  )

sdt
ggsave(
  file.path(out_fig, "distance_Chlorobium_core.svg"),
  sdt,
  width = 2,
  height = 3
)

ggsave(
  file.path(out_fig, "distance_Chlorobium_core.png"),
  sdt,
  width  = 2,
  height = 3,
  dpi    = 300
)

