
# ---- 0. Libraries -----------------------------------------------------------
library(ape)        # read.tree, drop.tip, Ntip
library(phangorn)   # midpoint()
library(ggtree)     # ggtree, geom_*, theme_tree2
library(ggplot2)
library(dplyr)
library(tibble)
library(stringr)
library(patchwork)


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

GTDB_BAC <- file.path(my_tab, "gtdbtk.bac120.summary.tsv")
GTDB_ARC <- file.path(my_tab, "gtdbtk.ar53.summary.tsv")

snap       <- readRDS(SNAP_FILE)
mag_hc_tax <- snap$mag_hc_tax

meta_simple <- mag_hc %>%
  left_join(skani_tbl, by = "bin_short") %>%
  mutate(
    EnvironmentCombined = factor(EnvironmentCombined, levels = env_order),
    srr_id = str_extract(bin, "SRR\\d+"),
    taxon_label = case_when(
      !is.na(gtdb_genus) & gtdb_genus != "" &
        !str_detect(gtdb_genus, "^[A-Z]{2,}\\d") ~ gtdb_genus,
      !is.na(gtdb_family) & gtdb_family != ""   ~ paste0("f__", gtdb_family),
      !is.na(gtdb_order)  & gtdb_order  != ""   ~ paste0("o__", gtdb_order),
      TRUE ~ "unclassified"
    ),
    tip_display_simple = paste0(
      taxon_label, " (",
      sprintf("%.1f", depth_mid_cm), " cm; ",
      Site, ")"
    )
  )

n_total <- nrow(meta_simple)
cat("Simplified-tree metadata rows:", n_total, "\n")

# ============================================================================
# Archaeal / Bacterial MAG trees  —  with optional shared x-axis
# ============================================================================

# ---- 1. Config  (EDIT THESE) ------------------------------------------------
cols_env <- c(Marine     = "#C0392B",
              Transient  = "grey55",
              Freshwater = "#2E86C1")

X_MAX <- 1.5          # hardcoded x-axis upper limit for ALL trees

# meta_simple must already exist in the session, MAG-level, with columns:
#   bin, domain, tip_display, EnvironmentCombined

# ---- 2. Helper: locate a tree file -----------------------------------------
find_tree <- function(dir, stem,
                      exts = c("treefile", "contree", "nwk", "tree", "nex")) {
  if (!dir.exists(dir)) { warning("Directory not found: ", dir); return(NULL) }
  rx   <- paste0(stem, ".*\\.(", paste(exts, collapse = "|"), ")$")
  hits <- list.files(dir, pattern = rx, full.names = TRUE, recursive = TRUE)
  if (length(hits) == 0L) return(NULL)
  if (length(hits) > 1L)
    message("find_tree: multiple matches for '", stem,
            "', using: ", basename(hits[1]))
  hits[1]
}

# ---- 3. Simplified tree builder --------------------------------------------
# Tip labels come from meta_simple$tip_display. X-axis is HARD-FIXED to
# c(0, X_MAX) for every tree via coord_cartesian (zoom, never drops data).
build_tree_clean <- function(tree_raw, meta_sub, title_str, marker) {
  
  # --- guard: required columns ----------------------------------------------
  need <- c("bin", "EnvironmentCombined")
  miss <- setdiff(need, names(meta_sub))
  if (length(miss))
    stop(marker, ": meta_sub missing required column(s): ",
         paste(miss, collapse = ", "),
         "\n  available: ", paste(names(meta_sub), collapse = ", "))
  
  if (!"tip_display" %in% names(meta_sub)) {
    warning(marker, ": 'tip_display' not found in metadata - ",
            "falling back to bin names.")
    meta_sub <- mutate(meta_sub,
                       tip_display = str_remove(bin, "^MEGAHIT-"))
  }
  
  tree <- midpoint(tree_raw)
  
  tip_tbl <- tibble(
    tip_label = tree$tip.label,
    bin_match = str_remove(tip_label, "^MEGAHIT-")
  )
  
  ann <- tip_tbl %>%
    left_join(meta_sub %>% mutate(bin_match = str_remove(bin, "^MEGAHIT-")),
              by = "bin_match") %>%
    transmute(label       = tip_label,
              bin_match   = bin_match,
              tip_display = tip_display,
              Environment = EnvironmentCombined)
  
  keep_tips <- ann %>% filter(!is.na(Environment)) %>% pull(label)
  if (length(keep_tips) == 0)
    stop("No tree tips matched metadata in ", marker,
         ". Check bin naming / prefix removal.")
  
  tree_pruned <- drop.tip(tree, setdiff(tree$tip.label, keep_tips))
  
  tip_tbl2 <- tibble(
    tip_label = tree_pruned$tip.label,
    bin_match = str_remove(tip_label, "^MEGAHIT-")
  )
  ann2 <- tip_tbl2 %>%
    left_join(meta_sub %>% mutate(bin_match = str_remove(bin, "^MEGAHIT-")),
              by = "bin_match") %>%
    transmute(label       = tip_label,
              tip_display = tip_display,
              Environment = EnvironmentCombined)
  
  message(marker, ": plotting ", sum(!is.na(ann2$Environment)), " matched MAGs")
  
  ggtree(tree_pruned) +
    geom_tree(linewidth = 0.5, colour = "grey25") +
    geom_nodelab(
      aes(label = ifelse(
        !is.na(suppressWarnings(as.numeric(label))) &
          suppressWarnings(as.numeric(label)) >= 70, label, "")),
      size = 2.4, hjust = 1.2, vjust = -0.3, color = "grey50"
    ) +
    geom_tippoint(
      data = . %>% left_join(ann2 %>% select(label, Environment), by = "label"),
      aes(fill = Environment),
      shape = 21, size = 3.2, color = "grey20", stroke = 0.3, na.rm = TRUE
    ) +
    geom_tiplab(
      data = . %>% left_join(ann2 %>% select(label, tip_display), by = "label"),
      aes(label = tip_display),
      size = 3.6, color = "black", offset = 0.04, hjust = 0, linesize = 0
    ) +
    scale_fill_manual(values = cols_env, name = "Environment",
                      na.value = "grey70", drop = FALSE) +
    scale_x_continuous(expand = expansion(mult = c(0.02, 0))) +
    coord_cartesian(xlim = c(0, X_MAX), clip = "off") +
    geom_treescale(x = 0, y = -0.5, fontsize = 2.5,
                   linesize = 0.4, color = "grey40") +
    theme_tree2() +
    theme(legend.position = "bottom",
          plot.title    = element_text(size = 10, face = "bold"),
          plot.subtitle = element_text(size = 7, color = "grey40"),
          plot.margin   = margin(5, 5, 5, 5)) +
    labs(title    = title_str,
         subtitle = paste0(marker,
                           " · IQ-TREE ML · midpoint rooted · UFboot ≥70"))
}

# ---- 4. Locate trees --------------------------------------------------------
ALIGN_DIR <- file.path(base_dir, "GTDBTkIQTREE/align")
bac_file <- find_tree(ALIGN_DIR, "gtdbtk_bac120_MAGs")
arc_file <- find_tree(ALIGN_DIR, "gtdbtk_ar53_MAGs")

p_bac_clean <- NULL
p_arc_clean <- NULL

# ---- 5. Bacterial tree ------------------------------------------------------
if (!is.null(bac_file)) {
  meta_bac <- filter(meta_simple, domain == "Bacteria")
  message("Bacteria metadata rows: ", nrow(meta_bac))
  p_bac_clean <- build_tree_clean(
    read.tree(bac_file), meta_bac,
    title_str = paste0("Bacteria (n=", nrow(meta_bac), ")"),
    marker = "bac120")
  h_bac <- max(7, nrow(meta_bac) * 0.48)
  ggsave(file.path(out_fig, "MAG_bac120_tree_clean.svg"),
         p_bac_clean, width = 7, height = 4.5)
  ggsave(file.path(out_fig, "MAG_bac120_tree_clean.png"),
         p_bac_clean, width = 7, height = 4.5, dpi = 200)
  message("Saved MAG_bac120_tree_clean")
} else message("bac120 tree not found in ", ALIGN_DIR)

# ---- 6. Archaeal tree -------------------------------------------------------
if (!is.null(arc_file)) {
  meta_arc <- filter(meta_simple, domain == "Archaea")
  message("Archaea metadata rows: ", nrow(meta_arc))
  if (nrow(meta_arc) > 0) {
    p_arc_clean <- build_tree_clean(
      read.tree(arc_file), meta_arc,
      title_str = paste0("Archaea (n=", nrow(meta_arc), ")"),
      marker = "ar53")
    h_arc <- max(5, nrow(meta_arc) * 0.60)
    ggsave(file.path(out_fig, "MAG_ar53_tree_clean.svg"),
           p_arc_clean, width = 7, height = 3)
    ggsave(file.path(out_fig, "MAG_ar53_tree_clean.png"),
           p_arc_clean, width = 7, height = 3, dpi = 200)
    message("Saved MAG_ar53_tree_clean")
  } else message("No archaeal MAGs in metadata")
} else message("ar53 tree not found in ", ALIGN_DIR)









