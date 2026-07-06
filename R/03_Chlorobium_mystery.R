library(readr)
library(dplyr)
library(ggplot2)

# =============================================================================
# Chlorobium & Cyanobium MAG absence analysis
# =============================================================================



base_dir <- normalizePath("~/Documents/UiO/Stickelbacks/manuscript_final/MAGs/", mustWork = TRUE)
out_fig  <- "/Users/tubartol/Documents/UiO/Stickelbacks/manuscript_final/figures" 
out_tab  <- "/Users/tubartol/Documents/UiO/Stickelbacks/manuscript_final/tabels"
out_rds  <- "/Users/tubartol/Documents/UiO/Stickelbacks/manuscript_final/dataframes"
my_tab   <- "/Users/tubartol/Documents/UiO/Stickelbacks/manuscript_final/my_tabels"
META_FILE  <- file.path(my_tab,"meta_clean.csv")
MAP_FILE   <- file.path(my_tab, "bin_name_mapping.tsv")
SNAP_FILE   <- file.path(out_rds, "MAG_clustering_taxonomy_snapshot.rds")

GTDB_BAC <- file.path(my_tab, "gtdbtk.bac120.summary.tsv")
GTDB_ARC <- file.path(my_tab, "gtdbtk.ar53.summary.tsv")

snap       <- readRDS(SNAP_FILE)
mag_hc_tax <- snap$mag_hc_tax

c2b <- read_tsv("/Users/tubartol/Documents/UiO/Stickelbacks/manuscript_final/my_tabels/all_chunks_contig2bin.tsv", 
                col_names = c("contig", "bin"), 
                show_col_types = FALSE) %>%
  distinct(contig, .keep_all = TRUE)

contig_stats <- read_tsv("/Users/tubartol/Documents/UiO/Stickelbacks/manuscript_final/my_tabels/all_chunks_contigs.tsv", 
                         show_col_types = FALSE) %>%
  distinct(contig, .keep_all = TRUE)

# ------------------------------
# 2. Load Chlorobium
# ------------------------------

chloro_raw <- read_tsv("/Users/tubartol/Documents/UiO/Stickelbacks/manuscript_final/my_tabels/chlorobium_contigs_full.tsv", 
                       col_names = FALSE,
                       show_col_types = FALSE)

chloro <- chloro_raw %>%
  select(contig = X1, taxid = X2) %>%
  distinct(contig, .keep_all = TRUE)

chloro_full <- chloro %>%
  left_join(c2b, by = "contig") %>%
  left_join(contig_stats %>% 
              select(contig, contig_len, depth_mean_weighted, 
                     pydamage_mean_accuracy_weighted, pydamage_sum_reads), 
            by = "contig")

# ------------------------------
# 3. Load Cyanobium
# ------------------------------

cyano_raw <- read_tsv("/Users/tubartol/Documents/UiO/Stickelbacks/manuscript_final/my_tabels/cyanobium_contigs_full.tsv", 
                      col_names = FALSE,
                      show_col_types = FALSE)

cyano <- cyano_raw %>%
  select(contig = X1, taxid = X2) %>%
  distinct(contig, .keep_all = TRUE)

cyano_full <- cyano %>%
  left_join(c2b, by = "contig") %>%
  left_join(contig_stats %>% 
              select(contig, contig_len, depth_mean_weighted, 
                     pydamage_mean_accuracy_weighted, pydamage_sum_reads), 
            by = "contig")

# ------------------------------
# 4. Load Synechococcus 
# ------------------------------

synecho_raw <- read_tsv("/Users/tubartol/Documents/UiO/Stickelbacks/manuscript_final/my_tabels/synechococcus_contigs_full.tsv", 
                        col_names = FALSE,
                        show_col_types = FALSE)

synecho <- synecho_raw %>%
  select(contig = X1, taxid = X2) %>%
  distinct(contig, .keep_all = TRUE)

synecho_full <- synecho %>%
  left_join(c2b, by = "contig") %>%
  left_join(contig_stats %>% 
              select(contig, contig_len, depth_mean_weighted, 
                     pydamage_mean_accuracy_weighted, pydamage_sum_reads), 
            by = "contig")

# ------------------------------
# 5. Summary stats for all three
# ------------------------------

summary_all <- bind_rows(
  chloro_full %>% mutate(taxon = "Chlorobium"),
  cyano_full %>% mutate(taxon = "Cyanobium"),
  synecho_full %>% mutate(taxon = "Synechococcus")
) %>%
  group_by(taxon) %>%
  summarise(
    n_contigs = n(),
    n_binned = sum(!is.na(bin)),
    n_unbinned = sum(is.na(bin)),
    pct_binned = round(100 * n_binned / n(), 1),
    median_length = median(contig_len, na.rm = TRUE),
    median_depth = median(depth_mean_weighted, na.rm = TRUE),
    median_pydamage_reads = median(pydamage_sum_reads, na.rm = TRUE),
    .groups = "drop"
  )

print("=== Summary: Chlorobium, Cyanobium, Synechococcus ===")
print(summary_all)

# ------------------------------
# 6. Bin distribution (top bins for each taxon)
# ------------------------------

chloro_bins <- chloro_full %>%
  filter(!is.na(bin)) %>%
  count(bin, sort = TRUE, name = "n_contigs") %>%
  mutate(taxon = "Chlorobium")

cyano_bins <- cyano_full %>%
  filter(!is.na(bin)) %>%
  count(bin, sort = TRUE, name = "n_contigs") %>%
  mutate(taxon = "Cyanobium")

synecho_bins <- synecho_full %>%
  filter(!is.na(bin)) %>%
  count(bin, sort = TRUE, name = "n_contigs") %>%
  mutate(taxon = "Synechococcus")

print("\n=== Top 10 bins for Chlorobium ===")
print(head(chloro_bins, 10))

print("\n=== Top 10 bins for Cyanobium ===")
print(head(cyano_bins, 10))

print("\n=== Top 10 bins for Synechococcus ===")
print(head(synecho_bins, 10))

# ------------------------------
# 7. Combined bin summary
# ------------------------------

bin_summary <- bind_rows(chloro_bins, cyano_bins, synecho_bins) %>%
  group_by(taxon) %>%
  summarise(
    n_bins_with_contigs = n(),
    max_contigs_per_bin = max(n_contigs),
    median_contigs_per_bin = median(n_contigs),
    .groups = "drop"
  )

print("\n=== Bin fragmentation summary ===")
print(bin_summary)

# ------------------------------
# 8. Save outputs
# ------------------------------

# write_csv(summary_all, file.path(out_tab,"chloro_cyano_synecho_summary.csv"))
# write_csv(bin_summary, file.path(out_tab,"bin_fragmentation_summary.csv"))
# 
# write_csv(chloro_full,file.path(out_tab, "chlorobium_full_annotated.csv"))
# write_csv(cyano_full, file.path(out_tab, "cyanobium_full_annotated.csv"))
# write_csv(synecho_full,file.path(out_tab, "synechococcus_full_annotated.csv"))

