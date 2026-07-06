# =============================================================================
# Methanoregula-only ANI network
# Correct, explicit workflow
# =============================================================================

suppressPackageStartupMessages({
  library(ape)
  library(ggtree)
  library(ggrepel)
  library(dplyr)
  library(tidyr)
  library(stringr)
  library(tibble)
  library(readr)
  library(purrr)
  library(ggplot2)
  library(phangorn)   # midpoint()
})

# -----------------------------------------------------------------------------
# Paths
# -----------------------------------------------------------------------------
base_dir <- normalizePath("~/Documents/UiO/Stickelbacks/manuscript_final/MAGs/", mustWork = TRUE)
out_fig  <- "/Users/tubartol/Documents/UiO/Stickelbacks/manuscript_final/figures" 
out_tab  <- "/Users/tubartol/Documents/UiO/Stickelbacks/manuscript_final/tabels"
out_rds  <- "/Users/tubartol/Documents/UiO/Stickelbacks/manuscript_final/dataframes"
my_tab   <- "/Users/tubartol/Documents/UiO/Stickelbacks/manuscript_final/my_tabels"
META_FILE  <- file.path(my_tab,"meta_clean.csv")
MAP_FILE   <- file.path(my_tab, "bin_name_mapping.tsv")
PD_COMBINED <- file.path(my_tab, "pydamage_all_contigs_combined.tsv")
SNAP_FILE   <- file.path(out_rds, "MAG_clustering_taxonomy_snapshot.rds")
TAX_FILE <- file.path(my_tab, "prokka_23_ancient_MAGsQC_gdtb_tax.tsv")
CLASSIFY_DIR <- file.path(base_dir,"classify_full/classify")
GTDB_BAC <- file.path(my_tab, "gtdbtk.bac120.summary.tsv")
GTDB_ARC <- file.path(my_tab, "gtdbtk.ar53.summary.tsv")

snap       <- readRDS(SNAP_FILE)
mag_hc_tax <- snap$mag_hc_tax


# -----------------------------------------------------------------------------
# Plot settings
# -----------------------------------------------------------------------------
cols_env <- c(
  Marine      = "#CD5C5C",
  Transient   = "#71797E",
  Freshwater  = "#4682B4"
)

shape_env <- c(
  Marine      = 21,
  Transient   = 22,
  Freshwater  = 23
)

linetype_ani <- c(
  "Species (>=95%)" = "solid",
  "Genus (83-95%)"  = "dotted",
  "Below 83%"       = "dashed"
)

# -----------------------------------------------------------------------------
# Load inputs
# -----------------------------------------------------------------------------
snap   <- readRDS(SNAP_FILE)
mag_hc <- read.delim(TAX_FILE, stringsAsFactors = FALSE, check.names = FALSE)

stopifnot("ani_matrix" %in% names(snap))
stopifnot("MAG" %in% colnames(mag_hc))
stopifnot("gtdb_genus" %in% colnames(mag_hc))
stopifnot("EnvironmentCombined" %in% colnames(mag_hc))
stopifnot("CtoT0_mean" %in% colnames(mag_hc))

# -----------------------------------------------------------------------------
# Build symmetric ANI matrix
# -----------------------------------------------------------------------------
m_raw <- snap$ani_matrix
stopifnot(is.matrix(m_raw) || is.data.frame(m_raw))

m_raw <- as.matrix(m_raw)

if (is.null(rownames(m_raw)) || is.null(colnames(m_raw))) {
  stop("ANI matrix must have both rownames and colnames.")
}

if (!setequal(rownames(m_raw), colnames(m_raw))) {
  stop("ANI matrix rownames and colnames are not the same set. Fix matrix construction first.")
}

m_sym <- pmax(m_raw, t(m_raw), na.rm = TRUE)
diag(m_sym) <- 100

if (!isSymmetric(m_sym)) {
  stop("Symmetrized ANI matrix is still not symmetric.")
}

cat("ANI matrix dimensions:", nrow(m_sym), "x", ncol(m_sym), "\n")

# -----------------------------------------------------------------------------
# Restrict to Methanoregula MAGs from metadata
# -----------------------------------------------------------------------------
meth_meta <- mag_hc %>%
  filter(gtdb_genus == "Methanoregula") %>%
  mutate(
    MAG = as.character(MAG),
    EnvironmentCombined = factor(EnvironmentCombined,
                                 levels = c("Marine", "Transient", "Freshwater"))
  ) %>%
  arrange(EnvironmentCombined, SampleID, depth_mid_cm)

cat("Methanoregula MAGs in mag_hc:", nrow(meth_meta), "\n")
print(meth_meta %>%
        select(MAG, SampleID, Site, depth_mid_cm, EnvironmentCombined,
               Completeness, Redundancy, red_value, red_rank, CtoT0_mean))

if (nrow(meth_meta) == 0) {
  stop("No Methanoregula MAGs found in mag_hc.")
}

# -----------------------------------------------------------------------------
# Name concordance check: mag_hc MAG names vs ANI matrix names
# -----------------------------------------------------------------------------
ani_names <- rownames(m_sym)
meth_names <- meth_meta$MAG

missing_in_ani <- setdiff(meth_names, ani_names)
extra_in_ani   <- setdiff(ani_names, mag_hc$MAG)

cat("\nMethanoregula missing from ANI matrix:", length(missing_in_ani), "\n")
if (length(missing_in_ani) > 0) print(missing_in_ani)

# This is not necessarily an error for extra_in_ani globally,
# but missing Methanoregula is a problem for your intended plot.
if (length(missing_in_ani) > 0) {
  stop("At least one Methanoregula MAG is absent from the ANI matrix. Fix naming or ANI input set before plotting.")
}

# -----------------------------------------------------------------------------
# Extract Methanoregula-only ANI submatrix
# -----------------------------------------------------------------------------
m_meth <- m_sym[meth_names, meth_names, drop = FALSE]

cat("\nMethanoregula ANI submatrix:\n")
print(round(m_meth, 2))

# write_csv(
#   as.data.frame(m_meth) %>% rownames_to_column("MAG"),
#   file.path(out_tab, "Methanoregula_ANI_submatrix.csv")
# )

# -----------------------------------------------------------------------------
# Long-format pair table
# Keep all off-diagonal values > 0.
# If you want to inspect zeros too, do that separately.
# -----------------------------------------------------------------------------
ani_pairs_meth <- m_meth %>%
  as.data.frame() %>%
  rownames_to_column("MAG_A") %>%
  pivot_longer(-MAG_A, names_to = "MAG_B", values_to = "ANI") %>%
  filter(MAG_A < MAG_B) %>%
  mutate(
    ANI = as.numeric(ANI),
    ani_category = case_when(
      ANI >= 95 ~ "Species (>=95%)",
      ANI >= 83 ~ "Genus (83-95%)",
      ANI > 0   ~ "Below 83%",
      TRUE      ~ "No hit"
    )
  ) %>%
  left_join(
    meth_meta %>% select(MAG, EnvironmentCombined, SampleID, Site, depth_mid_cm, CtoT0_mean),
    by = c("MAG_A" = "MAG")
  ) %>%
  mutate(
    env_A = EnvironmentCombined,
    sample_A = SampleID,
    site_A = Site,
    depth_A = depth_mid_cm,
    CtoT0_A = CtoT0_mean
  ) %>%
  left_join(
    meth_meta %>% select(MAG, EnvironmentCombined, SampleID, Site, depth_mid_cm, CtoT0_mean),
    by = c("MAG_B" = "MAG")
  ) %>%
  mutate(
    env_B = EnvironmentCombined,
    sample_B = SampleID,
    site_B = Site,
    depth_B = depth_mid_cm,
    CtoT0_B = CtoT0_mean
  ) %>%
  mutate(
    same_env = env_A == env_B
  ) %>%
  arrange(desc(ANI))

print(ani_pairs_meth, n = Inf)

# write_csv(
#   ani_pairs_meth,
#   file.path(out_tab, "Methanoregula_ANI_pairs_all.csv")
# )


# =============================================================================
# Methanoregula subtree — fixed
#   - k-nearest modern refs selected AFTER computing patristic distances
#   - ggrepel labels
#   - compact figure
#   - real distance matrices written to disk
# =============================================================================


# ---- params ------------------------------------------------------------------
K_NEAREST   <- 3      # nearest refs to keep PER ancient MAG (union across MAGs)
MIN_REFS    <- 8      # if union < this, top up with next-nearest globally
ROOT_METHOD <- "midpoint"   # "midpoint" or "none"

# ---- load classify tree ------------------------------------------------------
arc_classify <- file.path(CLASSIFY_DIR, "gtdbtk.ar53.classify.tree")
stopifnot(file.exists(arc_classify))
arc_tree <- read.tree(arc_classify)

# ---- ancient MAG metadata (Methanoregula only) -------------------------------
mreg_meta <- mag_hc %>%
  filter(gtdb_genus == "Methanoregula") %>%
  mutate(EnvironmentCombined = factor(EnvironmentCombined, levels = env_order)) %>%
  arrange(EnvironmentCombined, Site, depth_mid_cm)

stopifnot(nrow(mreg_meta) > 0)

# robust tip-name matching: try raw, then MEGAHIT-stripped
match_mag_to_tip <- function(bin_vec, tree_tips) {
  hits <- bin_vec[bin_vec %in% tree_tips]
  if (length(hits) == length(bin_vec)) return(setNames(bin_vec, bin_vec))
  # try with MEGAHIT- prefix added
  alt <- paste0("MEGAHIT-", bin_vec)
  hits2 <- alt[alt %in% tree_tips]
  # try stripped
  alt2 <- str_remove(bin_vec, "^MEGAHIT-")
  hits3 <- alt2[alt2 %in% tree_tips]
  candidates <- c(hits, hits2, hits3)
  candidates <- candidates[!duplicated(candidates)]
  if (length(candidates) == 0) {
    stop("No MAG bins matched tree tips. Examples expected: ",
         paste(head(bin_vec, 3), collapse = ", "),
         " | Examples in tree: ",
         paste(head(tree_tips, 3), collapse = ", "))
  }
  setNames(candidates, candidates)
}

mag_tip_map <- match_mag_to_tip(mreg_meta$bin, arc_tree$tip.label)
mag_tips    <- unname(mag_tip_map)

cat("Ancient Methanoregula MAGs matched to tree:", length(mag_tips), "/",
    nrow(mreg_meta), "\n")

# ---- all candidate Methanoregula refs (unrestricted) -------------------------
all_mreg_refs <- ref_labels %>%
  filter(str_detect(gtdb_taxonomy, fixed("Methanoregula"))) %>%
  pull(tip_in_tree) %>%
  intersect(arc_tree$tip.label) %>%
  setdiff(mag_tips)

cat("Candidate Methanoregula refs in tree (before k-nearest):",
    length(all_mreg_refs), "\n")
stopifnot(length(all_mreg_refs) >= 1)

# ---- compute distances on the FULL Methanoregula clade -----------------------
# keep.tip preserves patristic distances among retained tips, so we can prune
# once after k-nearest selection without distortion.
full_keep <- unique(c(mag_tips, all_mreg_refs))
full_sub  <- keep.tip(arc_tree, full_keep)
D_full    <- cophenetic.phylo(full_sub)

# ---- k-nearest refs per MAG, then union --------------------------------------
nearest_per_mag <- map_dfr(mag_tips, function(mag) {
  d_vec <- D_full[mag, intersect(all_mreg_refs, colnames(D_full))]
  ord   <- order(d_vec)
  tibble(
    MAG_label = mag,
    rank      = seq_along(ord)[seq_len(min(K_NEAREST, length(ord)))],
    ref_tip   = names(d_vec)[ord][seq_len(min(K_NEAREST, length(ord)))],
    dist      = unname(d_vec[ord][seq_len(min(K_NEAREST, length(ord)))])
  )
})

selected_refs <- unique(nearest_per_mag$ref_tip)

# top up to MIN_REFS using globally-nearest leftovers
if (length(selected_refs) < MIN_REFS) {
  leftovers <- setdiff(all_mreg_refs, selected_refs)
  if (length(leftovers) > 0) {
    # take refs with smallest min-distance to ANY ancient MAG
    extra_ranked <- map_dfr(leftovers, function(r) {
      tibble(ref_tip = r, min_dist = min(D_full[mag_tips, r]))
    }) %>% arrange(min_dist)
    need <- MIN_REFS - length(selected_refs)
    selected_refs <- c(selected_refs,
                       head(extra_ranked$ref_tip, need))
  }
}

cat("Refs retained after k-nearest (k=", K_NEAREST, "): ",
    length(selected_refs), "\n", sep = "")

# ---- build final subtree -----------------------------------------------------
sub_tree <- keep.tip(arc_tree, unique(c(mag_tips, selected_refs)))
if (ROOT_METHOD == "midpoint" && !is.null(sub_tree$edge.length)) {
  sub_tree <- midpoint(sub_tree)
}

# ---- distance matrices to disk -----------------------------------------------
D_sub <- cophenetic.phylo(sub_tree)

# square matrix: ancient MAGs × selected refs
D_mag_ref <- D_sub[mag_tips, selected_refs, drop = FALSE]
# write.csv(
#   D_mag_ref,
#   file.path(out_tab, "Methanoregula_distmat_MAG_vs_ref.csv"),
#   row.names = TRUE
# )

# square matrix: ancient × ancient
if (length(mag_tips) >= 2) {
  D_mag_mag <- D_sub[mag_tips, mag_tips, drop = FALSE]
  write.csv(
    D_mag_mag,
    file.path(TAB_DIR, "Methanoregula_distmat_MAG_vs_MAG.csv"),
    row.names = TRUE
  )
}

# nearest-neighbour table (now actually nearest)
nearest_ref_tbl <- nearest_per_mag %>%
  filter(rank == 1) %>%
  left_join(
    ref_labels %>% select(ref_tip = tip_in_tree, tip_label_display),
    by = "ref_tip"
  ) %>%
  left_join(
    mreg_meta %>%
      mutate(MAG_label = mag_tip_map[bin]) %>%
      select(MAG_label, MAG_env = EnvironmentCombined,
             Site, depth_mid_cm),
    by = "MAG_label"
  ) %>%
  arrange(MAG_env, dist)


# ---- annotation table for plotting -------------------------------------------
ann_mreg <- tibble(label = sub_tree$tip.label) %>%
  left_join(
    mreg_meta %>%
      mutate(label = mag_tip_map[bin]) %>%
      select(label, EnvironmentCombined, Site, depth_mid_cm,
             gtdb_genus, gtdb_family, gtdb_order),
    by = "label"
  ) %>%
  left_join(
    ref_labels %>% select(label = tip_in_tree, tip_label_display),
    by = "label"
  ) %>%
  mutate(
    is_ancient = label %in% mag_tips,
    display_label = if_else(
      is_ancient,
      paste0(coalesce(gtdb_genus, gtdb_family, gtdb_order, "Methanoregula"),
             " (", Site, "; ", sprintf("%.1f", depth_mid_cm), " cm)"),
      NA_character_
    ),
    ref_label_short = if_else(
      !is_ancient,
      str_trunc(tip_label_display, 55, ellipsis = ".."),
      NA_character_
    )
  )

# ---- compact subtree plot ----------------------------------------------------
tree_plot_obj <- ggtree(sub_tree, size = 0.4, color = "grey25")
tip_layout    <- tree_plot_obj$data %>%
  filter(isTip) %>%
  left_join(ann_mreg, by = "label")

p_mreg_subtree <- tree_plot_obj +
  # refs: small grey dots
  geom_point(
    data = tip_layout %>% filter(!is_ancient),
    aes(x = x, y = y),
    shape = 21, size = 1.1, fill = "grey80", colour = "grey45", stroke = 0.2
  ) +
  # ancient MAGs: coloured
  geom_point(
    data = tip_layout %>% filter(is_ancient),
    aes(x = x, y = y, fill = EnvironmentCombined),
    shape = 21, size = 2.6, colour = "grey20", stroke = 0.3
  ) +
  # ancient labels (repelled)
  geom_text_repel(
    data = tip_layout %>% filter(is_ancient),
    aes(x = x, y = y, label = display_label),
    size = 2.6, colour = "black",
    nudge_x = 0.02, direction = "y", hjust = 0,
    segment.size = 0.2, segment.color = "grey60",
    box.padding = 0.2, max.overlaps = Inf
  ) +
  # ref labels (repelled, smaller, grey)
  geom_text_repel(
    data = tip_layout %>% filter(!is_ancient),
    aes(x = x, y = y, label = ref_label_short),
    size = 2.0, colour = "grey35",
    nudge_x = 0.02, direction = "y", hjust = 0,
    segment.size = 0.15, segment.color = "grey75",
    box.padding = 0.15, max.overlaps = Inf
  ) +
  scale_fill_manual(values = cols_env, name = "Ancient environment", drop = FALSE) +
  scale_x_continuous(expand = expansion(mult = c(0.02, 0.45))) +
  geom_treescale(fontsize = 2, linesize = 0.3, color = "grey40") +
  theme_tree2() +
  theme(
    legend.position  = "bottom",
    legend.text      = element_text(size = 7),
    legend.title     = element_text(size = 8, face = "bold"),
    legend.key.size  = unit(0.35, "cm"),
    plot.title       = element_text(size = 9, face = "bold"),
    plot.subtitle    = element_text(size = 7, colour = "grey40"),
    plot.margin      = margin(3, 3, 3, 3)
  ) +
  labs(
    title    = "Methanoregula phylogenetic placement",
    subtitle = sprintf("%d ancient MAG(s); %d-nearest modern refs per MAG (union)",
                       length(mag_tips), K_NEAREST)
  )

# compact dimensions
fig_h <- max(3.5, Ntip(sub_tree) * 0.18)
fig_w <- 6.5

ggsave(file.path(out_fig, "tree_Methanoregula_subtree.svg"),
       p_mreg_subtree, width = fig_w, height = fig_h)
ggsave(file.path(out_fig, "tree_Methanoregula_subtree.png"),
       p_mreg_subtree, width = fig_w, height = fig_h, dpi = 300)

# ---- distance-matrix heatmap (optional companion) ----------------------------
hm_df <- as.data.frame(D_mag_ref) %>%
  rownames_to_column("MAG") %>%
  pivot_longer(-MAG, names_to = "Ref", values_to = "dist") %>%
  left_join(
    ref_labels %>% select(Ref = tip_in_tree, ref_short = tip_label_display),
    by = "Ref"
  ) %>%
  mutate(ref_short = str_trunc(coalesce(ref_short, Ref), 40, ellipsis = ".."))

p_hm <- ggplot(hm_df, aes(x = ref_short, y = MAG, fill = dist)) +
  geom_tile(colour = "white", linewidth = 0.2) +
  geom_text(aes(label = sprintf("%.3f", dist)), size = 2.2, colour = "grey15") +
  scale_fill_gradient(low = "#FFF7BC", high = "#CC4C02",
                      name = "Patristic\ndistance") +
  labs(x = NULL, y = NULL,
       title = "Methanoregula MAG → nearest modern refs") +
  theme_minimal(base_size = 8) +
  theme(
    axis.text.x      = element_text(angle = 45, hjust = 1),
    panel.grid       = element_blank(),
    plot.title       = element_text(face = "bold", size = 9),
    legend.position  = "right",
    legend.key.height = unit(0.6, "cm")
  )

ggsave(file.path(out_fig, "Methanoregula_distmat_heatmap.svg"),
       p_hm,
       width  = max(4, 0.45 * length(selected_refs) + 2),
       height = max(2.5, 0.4 * length(mag_tips) + 1.5))
ggsave(file.path(out_fig, "Methanoregula_distmat_heatmap.png"),
       p_hm,
       width  = max(4, 0.45 * length(selected_refs) + 2),
       height = max(2.5, 0.4 * length(mag_tips) + 1.5),
       dpi    = 300)


# ---- distance-matrix heatmap (optional companion) ----------------------------

# Build a UNIQUE short label per reference (accession appended -> never collides)
ref_short_tbl <- ref_labels %>%
  transmute(Ref = tip_in_tree, raw = tip_label_display) %>%
  mutate(
    raw       = coalesce(raw, Ref),
    raw       = str_remove(raw, "^Methanoregula(ceae archaeon|\\s*sp\\.)\\s*"),
    raw       = str_remove_all(raw, "[()]"),
    ref_short = paste0(str_trunc(raw, 50, ellipsis = ".."),
                       " · ", str_remove(Ref, "^[A-Z]+_[A-Z]+_"))
  ) %>%
  select(Ref, ref_short)

hm_df <- as.data.frame(D_mag_ref) %>%
  rownames_to_column("MAG") %>%
  pivot_longer(-MAG, names_to = "Ref", values_to = "dist") %>%
  left_join(ref_short_tbl, by = "Ref") %>%
  left_join(
    meta_simple %>% select(MAG = bin, mag_label = tip_display),
    by = "MAG"
  ) %>%
  mutate(
    mag_label = coalesce(mag_label, MAG),
    # mag_label = str_remove(mag_label, "^Methanoregula\\s*"),
    # mag_label = str_remove_all(mag_label, "[()]"),
    ref_short = coalesce(ref_short, Ref)
  )

# row order: MAGs by site + depth
mag_order <- hm_df %>% distinct(mag_label) %>% arrange(mag_label) %>% pull(mag_label)

# column order: refs by mean distance (closest left -> farthest right)
ref_order <- hm_df %>%
  group_by(ref_short) %>%
  summarise(mean_d = mean(dist, na.rm = TRUE), .groups = "drop") %>%
  arrange(mean_d) %>%
  pull(ref_short)

hm_df <- hm_df %>%
  mutate(mag_label = factor(mag_label, levels = mag_order),
         ref_short = factor(ref_short, levels = ref_order))

# --- fill scale -------------------------------------------------------------
# Patristic distance = cumulative branch length (subs/site), NOT 0-1.
# Default: track the actual data range (informative).
FILL_LIM <- c(0, max(hm_df$dist, na.rm = TRUE) * 1.05)
# To force a literal 0-1 axis instead, uncomment:
# FILL_LIM <- c(0, 1)

p_hm <- ggplot(hm_df, aes(x = ref_short, y = mag_label, fill = dist)) +
  geom_tile(colour = "white", linewidth = 0.2) +
  geom_text(aes(label = sprintf("%.3f", dist)),
            size = 2.2, colour = "grey15") +
  scale_fill_gradient(low = "#FFF7BC", high = "#CC4C02",
                      name   = "Patristic\ndistance\n(subs/site)",
                      limits = FILL_LIM) +
  labs(x = NULL, y = NULL,
       title = "Methanoregula MAG → nearest modern refs") +
  theme_minimal(base_size = 8) +
  theme(
    axis.text.x       = element_text(angle = 45, hjust = 1),
    panel.grid        = element_blank(),
    plot.title        = element_text(face = "bold", size = 9),
    legend.position   = "right",
    legend.key.height = unit(0.6, "cm"),
    plot.margin       = margin(5, 10, 80, 5)        # room for long rotated x labels
  )

ggsave(file.path(FIG_DIR, "Methanoregula_distmat_heatmap.svg"),
       p_hm,
       width  = max(7, 0.7 * length(unique(hm_df$ref_short)) + 2.5),
       height = max(3, 0.5 * length(unique(hm_df$mag_label)) + 2))
ggsave(file.path(FIG_DIR, "Methanoregula_distmat_heatmap.png"),
       p_hm,
       width  = max(7, 0.7 * length(unique(hm_df$ref_short)) + 2.5),
       height = max(3, 0.5 * length(unique(hm_df$mag_label)) + 2),
       dpi    = 300)

# ---- ancient-only distance classes (all env pairs, not just FW-Tr) -----------
if (length(mag_tips) >= 2) {
  D_mm <- D_sub[mag_tips, mag_tips]
  env_lookup <- setNames(
    as.character(mreg_meta$EnvironmentCombined),
    mag_tip_map[mreg_meta$bin]
  )
  
  dist_df <- as.data.frame(D_mm) %>%
    rownames_to_column("A") %>%
    pivot_longer(-A, names_to = "B", values_to = "patristic") %>%
    filter(A < B) %>%
    mutate(
      env_A = env_lookup[A],
      env_B = env_lookup[B],
      pair  = map2_chr(env_A, env_B, ~paste(sort(c(.x, .y)), collapse = "–"))
    ) %>%
    arrange(pair, patristic)
  
  write_csv(dist_df,
            file.path(TAB_DIR, "Methanoregula_ancient_patristic_pairs.csv"))
  
  p_dist <- ggplot(dist_df, aes(x = pair, y = patristic)) +
    geom_jitter(width = 0.12, height = 0, size = 2.2, alpha = 0.8,
                colour = "grey30") +
    stat_summary(fun = median, geom = "crossbar",
                 width = 0.35, colour = "firebrick",
                 linewidth = 0.4, fatten = 0) +
    labs(x = NULL, y = "Patristic distance (subs/site)",
         title = "Methanoregula ancient-only pairwise distances") +
    theme_bw(base_size = 9) +
    theme(
      panel.grid.minor = element_blank(),
      axis.text.x      = element_text(angle = 30, hjust = 1),
      plot.title       = element_text(face = "bold", size = 9)
    )
  
  ggsave(file.path(FIG_DIR, "Methanoregula_ancient_distances.svg"),
         p_dist, width = 4, height = 3)
  ggsave(file.path(FIG_DIR, "Methanoregula_ancient_distances.png"),
         p_dist, width = 4, height = 3, dpi = 300)
}


# ---- Ancient-only Methanoregula pairwise distance heatmap -------------------
# Dependencies in the session:
#   D_sub        : square patristic distance matrix from the pruned subtree
#   mag_tips     : character vector of ancient MAG tip names in the tree
#   mag_tip_map  : named vector  bin -> tip
#   mreg_meta    : meta_simple rows for the Methanoregula MAGs
#                  (must contain: bin, tip_display, EnvironmentCombined)
#   cols_env     : named environment colour palette
#   FIG_DIR      : output directory

mreg_meta <- mreg_meta %>%
  left_join(meta_simple %>% select(bin, tip_display), by = "bin")


# ---- Ancient-only Methanoregula pairwise distance heatmap (robust) ---------
if (length(mag_tips) >= 2) {
  
  ## ----- lookups from meta_simple ------------------------------------------
  mag_meta_local <- meta_simple %>%
    filter(bin %in% names(mag_tip_map)) %>%
    mutate(tip = unname(mag_tip_map[bin]))
  
  req_cols <- c("bin", "tip_display", "EnvironmentCombined")
  miss <- setdiff(req_cols, names(mag_meta_local))
  if (length(miss) || nrow(mag_meta_local) == 0)
    stop("meta_simple is missing rows or columns for the Methanoregula MAGs:",
         "\n  missing cols: ", paste(miss, collapse = ", "),
         "\n  rows matched: ", nrow(mag_meta_local))
  
  env_lookup <- setNames(as.character(mag_meta_local$EnvironmentCombined),
                         mag_meta_local$tip)
  label_lookup <- setNames(
    str_remove_all(
      str_remove(mag_meta_local$tip_display, "^Methanoregula\\s*"),
      "[()]"
    ),
    mag_meta_local$tip
  )
  
  ## ----- matrix ------------------------------------------------------------
  D_mm <- D_sub[mag_tips, mag_tips]
  
  hm_anc <- as.data.frame(D_mm) %>%
    rownames_to_column("A") %>%
    pivot_longer(-A, names_to = "B", values_to = "dist") %>%
    mutate(
      A_label   = label_lookup[A],
      B_label   = label_lookup[B],
      env_A     = env_lookup[A],
      env_B     = env_lookup[B],
      dist_plot = ifelse(A == B, NA_real_, dist)
    )
  
  ## ----- order -------------------------------------------------------------
  ord_tbl <- tibble(label = label_lookup, env = env_lookup) %>%
    distinct() %>%
    arrange(env, label)
  ord       <- ord_tbl$label
  axis_cols <- cols_env[ord_tbl$env]
  
  hm_anc <- hm_anc %>%
    mutate(A_label = factor(A_label, levels = ord),
           B_label = factor(B_label, levels = ord))
  
  ## ----- plot --------------------------------------------------------------
  FILL_LIM_ANC <- c(0, max(hm_anc$dist_plot, na.rm = TRUE) * 1.05)
  
  p_hm_anc <- ggplot(hm_anc,
                     aes(x = B_label, y = A_label, fill = dist_plot)) +
    geom_tile(colour = "white", linewidth = 0.3) +
    geom_text(aes(label = ifelse(is.na(dist_plot), "",
                                 sprintf("%.2f", dist_plot))),
              size = 3, colour = "grey15") +
    scale_fill_gradient(low      = "#FFF7BC",
                        high     = "#CC4C02",
                        name     = "Patristic\ndistance\n(subs/site)",
                        limits   = c(0, 0.3),         # <-- fixed, biologically meaningful range
                        na.value = "grey92") +
    labs(x = NULL, y = NULL,
         title    = "Methanoregula ancient MAG pairwise distances",
         subtitle = "Axis labels coloured by environment · diagonal blanked") +
    theme_minimal(base_size = 8) +
    theme(
      axis.text.x       = element_text(angle = 45, hjust = 1,
                                       colour = axis_cols, size = 12),
      axis.text.y       = element_text(colour = axis_cols, size = 12),
      panel.grid        = element_blank(),
      plot.title        = element_text(face = "bold", size = 9),
      plot.subtitle     = element_text(size = 7, colour = "grey40"),
      legend.position   = "right",
      legend.key.height = unit(0.6, "cm"),
      plot.margin       = margin(5, 10, 30, 5)
    )

# ---- snapshot ----------------------------------------------------------------
saveRDS(
  list(
    mreg_meta       = mreg_meta,
    ann_mreg        = ann_mreg,
    nearest_per_mag = nearest_per_mag,
    nearest_ref_tbl = nearest_ref_tbl,
    D_mag_ref       = D_mag_ref,
    sub_tree        = sub_tree
  ),
  file.path(TAB_DIR, "Methanoregula_subtree_snapshot.rds")
)

message("Done — Methanoregula subtree + distance matrices written.")
  
  

  

  