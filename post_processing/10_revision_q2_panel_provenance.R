# =============================================================================
# 10_revision_q2_panel_provenance.R
#
# PURPOSE
#   Answer, genus by genus, WHERE each member of the competitive-mapping panel
#   came from. 
#
# REQUIRES
#   - top1_species_per_genus.tsv ...... the actual panel, 104 rows (genus, TaxID)
#   - Supplementary_Table_S8.csv ...... IndVal.g indicators, header on row 3
#   - Supplementary_Table_S9.xlsx ..... sheet S9A_depth_stouffer, header on row 2
#   - DIAG_q2_kitome_genera_as_used.tsv ... the 18-genus kitome list
#   - Supplementary_Table_S10.csv ..... damage results, header on row 3
#   - DIAG_q2_genus_set_membership_as_used.tsv ... the 158-genus Fig 1 matrix
#   - 261123_auth_rel_61.txt .......... the Fig 2A ordination set
#   - ST_unknown_like_taxa_from_sinks_genus.csv ... the SourceTracker sink-
#       enrichment list, written by 00_sourceTracker.R:670-672. NOT in the
#       claude workspace. Without it, 63 of the 104 stay unexplained.
#
# =============================================================================

suppressPackageStartupMessages({
  library(data.table); library(dplyr); library(tidyr)
  library(readr);      library(readxl); library(stringr)
})

# =============================================================================
# EDIT HERE — every path and threshold used below is set in this block
# =============================================================================

rev_dir  <- path.expand("revision_analyses")
gh_dir   <- path.expand("github")
in_diag  <- file.path(rev_dir, "ouput_marginal")

sup_dir  <- file.path(gh_dir,  "Supplementary_Tables")
out_tab  <- in_diag

f_panel  <- file.path(rev_dir, "top1_species_per_genus.tsv")
f_s8     <- file.path(sup_dir, "Supplementary_Table_S8.csv")
f_s9     <- file.path(sup_dir, "Supplementary_Table_S9.xlsx")
f_s10    <- file.path(sup_dir, "Supplementary_Table_S10.csv")
f_kitome <- file.path(in_diag, "DIAG_q2_kitome_genera_as_used.tsv")
f_member <- file.path(in_diag, "DIAG_q2_genus_set_membership_as_used.tsv")
f_set61  <- file.path(in_diag, "261123_auth_rel_61.txt")

## The SourceTracker list. Set this to wherever 00_sourceTracker.R wrote it.
## Leave as-is and the script reports the column as NA rather than guessing.
f_st     <- path.expand("~/Documents/UiO/Stickelbacks/manuscript_final/tabels/ST_unknown_like_taxa_from_sinks_genus.csv")

indval_q_max  <- 0.10   # BH q cutoff claimed in SI:143. S8 ships already filtered.
s9_robust_only <- TRUE  # TRUE = count only robust == 1 (SI:147 "robust" criterion)

# =============================================================================
# 1. READ THE PANEL — this is the ground truth, not the manuscript's "99"
# =============================================================================

if (!file.exists(f_panel)) stop("Panel file not found: ", f_panel)

panel <- fread(f_panel) %>%
  as_tibble() %>%
  mutate(genus = str_trim(genus)) %>%
  filter(genus != "") %>%
  distinct(genus, TaxID)

cat("\n== PANEL ==\n")
cat("  genera :", nrow(panel), "\n")
cat("  taxids :", n_distinct(panel$TaxID), "  (equal => one genome per genus)\n")

# =============================================================================
# 2. READ EACH CANDIDATE SOURCE
# =============================================================================

## S8 — IndVal.g single-environment indicators. Real header is row 3.
s8 <- fread(f_s8, skip = 2) %>%
  as_tibble() %>%
  mutate(taxon = str_trim(taxon)) %>%
  filter(taxon != "", !is.na(p_adj), p_adj < indval_q_max)

indval_genera <- unique(s8$taxon)

## S9A — depth trends. Real header is row 2.
s9 <- read_excel(f_s9, sheet = "S9A_depth_stouffer", skip = 1) %>%
  mutate(taxon = str_trim(taxon)) %>%
  filter(taxon != "")

s9_genera <- if (s9_robust_only) {
  s9 %>% filter(as.numeric(robust) == 1) %>% pull(taxon) %>% unique()
} else {
  unique(s9$taxon)
}

## Kitome / reagent-contaminant list
kitome_genera <- fread(f_kitome) %>%
  as_tibble() %>%
  pull(kitome_genus) %>% str_trim() %>% unique()

## S10 — which panel genera actually produced reportable alignments
s10 <- fread(f_s10, skip = 2) %>% as_tibble()
s10_genera <- s10 %>% pull(genus) %>% str_trim() %>% unique()

## The Fig 1 158-genus matrix
member <- fread(f_member) %>% as_tibble()
m158_genera <- member %>% filter(in_X_counts == TRUE) %>% pull(genus) %>% str_trim()

## The Fig 2A ordination set
set61_genera <- read_lines(f_set61) %>% str_trim()
set61_genera <- set61_genera[set61_genera != ""]

## SourceTracker sink-enrichment list — the third panel ingredient
if (file.exists(f_st)) {
  st_genera <- read_csv(f_st, show_col_types = FALSE) %>%
    pull(genus) %>% str_trim() %>% unique()
  st_available <- TRUE
  cat("  SourceTracker list read:", length(st_genera), "genera\n")
} else {
  st_genera <- character(0)
  st_available <- FALSE
  cat("\n!! SourceTracker list NOT FOUND at:\n   ", f_st, "\n",
      "   The sourcetracker column will be NA and the unexplained count\n",
      "   will be an upper bound. Set f_st in the EDIT HERE block.\n", sep = "")
}

# =============================================================================
# 3. ONE ROW PER PANEL GENUS
# =============================================================================

provenance <- panel %>%
  mutate(
    in_indval_S8   = genus %in% indval_genera,
    in_depth_S9A   = genus %in% s9_genera,
    in_kitome      = genus %in% kitome_genera,
    in_sourcetrack = if (st_available) genus %in% st_genera else NA,
    in_158_matrix  = genus %in% m158_genera,
    in_S10         = genus %in% s10_genera,
    in_61_ordin    = genus %in% set61_genera
  ) %>%
  rowwise() %>%
  mutate(
    n_screens_hit = sum(c(in_indval_S8, in_depth_S9A, in_kitome,
                          isTRUE(in_sourcetrack))),
    provenance = {
      hits <- c("IndVal_S8"[in_indval_S8],
                "depth_S9A"[in_depth_S9A],
                "kitome"[in_kitome],
                "SourceTracker"[isTRUE(in_sourcetrack)])
      if (length(hits) == 0) "UNEXPLAINED" else paste(hits, collapse = "+")
    }
  ) %>%
  ungroup() %>%
  arrange(provenance, genus)

# =============================================================================
# 4. THE REVERSE DIRECTION — screened genera that did NOT make the panel
# =============================================================================

screened_not_on_panel <- bind_rows(
  tibble(genus = indval_genera,  screen = "IndVal_S8"),
  tibble(genus = s9_genera,      screen = "depth_S9A"),
  tibble(genus = kitome_genera,  screen = "kitome"),
  if (st_available) tibble(genus = st_genera, screen = "SourceTracker") else NULL
) %>%
  filter(!genus %in% panel$genus) %>%
  group_by(genus) %>%
  summarise(screens = paste(sort(unique(screen)), collapse = "+"),
            .groups = "drop") %>%
  mutate(in_158_matrix = genus %in% m158_genera,
         ## Why absent is NOT recorded anywhere. MS:4462 says "12 of the 13
         ## robust depth-associated genera had suitable reference genomes",
         ## so a reference-availability filter existed but was never written
         ## down per genus. Do not guess it.
         reason_absent = NA_character_) %>%
  arrange(desc(in_158_matrix), genus)

# =============================================================================
# 5. REPORT, THEN WRITE
# =============================================================================

cat("\n== PANEL PROVENANCE ==\n")
provenance %>% count(provenance, sort = TRUE) %>% as.data.frame() %>% print(row.names = FALSE)

cat("\n== PANEL MEMBERSHIP IN THE DOWNSTREAM SETS ==\n")
cat("  also in the Fig 1 158-genus matrix :", sum(provenance$in_158_matrix), "\n")
cat("  produced alignments (Table S10)    :", sum(provenance$in_S10), "\n")
cat("  in the Fig 2A ordination set       :", sum(provenance$in_61_ordin), "\n")

cat("\n== EACH SCREEN'S FATE ==\n")
screen_fate <- tibble(
  screen   = c("IndVal_S8", "depth_S9A", "kitome", "SourceTracker"),
  n_screen = c(length(indval_genera), length(s9_genera), length(kitome_genera),
               length(st_genera))
) %>%
  rowwise() %>%
  mutate(
    gset = list(switch(screen,
                       IndVal_S8     = indval_genera,
                       depth_S9A     = s9_genera,
                       kitome        = kitome_genera,
                       SourceTracker = st_genera)),
    n_on_panel = sum(gset %in% panel$genus),
    n_missing  = n_screen - n_on_panel
  ) %>%
  ungroup() %>%
  select(-gset)
print(as.data.frame(screen_fate), row.names = FALSE)

cat("\n== SCREENED BUT NOT ON THE PANEL ==\n")
cat("  genera :", nrow(screened_not_on_panel),
    " (of which in the 158 matrix:", sum(screened_not_on_panel$in_158_matrix), ")\n")

if (!dir.exists(out_tab)) stop("Output dir does not exist: ", out_tab)

f_out1 <- file.path(out_tab, "DIAG_q2_panel_provenance_as_used.tsv")
f_out2 <- file.path(out_tab, "DIAG_q2_screened_not_on_panel_as_used.tsv")
fwrite(provenance,            f_out1, sep = "\t")
fwrite(screened_not_on_panel, f_out2, sep = "\t")

cat("\n== WROTE ==\n")
cat("  ", f_out1, "\n")
cat("  ", f_out2, "\n")

cat("\n== SETTINGS ACTUALLY USED ==\n")
cat("  indval_q_max            :", indval_q_max, "\n")
cat("  s9_robust_only          :", s9_robust_only, "\n")
cat("  SourceTracker available :", st_available, "\n")
cat("  panel file              :", f_panel, "\n")

