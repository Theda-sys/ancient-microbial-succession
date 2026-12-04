# ============================================================
# Methanoregula ModABC / molybdate-tungstate transporter region
# Ancient MAGs vs modern references + Fig. 4B synteny
# ============================================================

library(tidyverse)
library(readxl)
library(openxlsx)
library(tibble)
# -------------------------------
# 0. Paths
# -------------------------------

BASE <- "orthofinder_results/Methanoregula"
OF_DIR   <- BASE
GFF_DIR  <- file.path(BASE, "prokka_v2")
OG_TSV   <- file.path(BASE, "Orthogroups.tsv")
OG_COUNT <- file.path(BASE, "Orthogroups.GeneCount.tsv")

S23_XLSX <- path.expand(
  "Supplementary_Tables/Supplementary_Table_S23.xlsx")

# -------------------------------
# 1. Required metadata
# -------------------------------
# ref_meta must contain: accession, use_for_absence, completeness, habitat
# use_for_absence = TRUE defines the 31 high-quality modern references.
f_ref_meta <- path.expand(
  "my_tables/Methanoregula_ref_habitat_metadata.csv")
if (!file.exists(f_ref_meta)) stop("ref_meta source not found: ", f_ref_meta)

ref_meta <- read_csv(f_ref_meta, show_col_types = FALSE) |>
  mutate(use_for_absence = as.logical(use_for_absence))

stopifnot(all(c("accession", "use_for_absence", "completeness", "habitat") %in% names(ref_meta)))
stopifnot(nrow(ref_meta) == 39L, sum(ref_meta$use_for_absence) == 31L)
cat("  ref_meta:", nrow(ref_meta), "references,",
    sum(ref_meta$use_for_absence), "flagged use_for_absence\n")

# -------------------------------
# 1b. modabc_ogs - the ModABC orthogroup key
# -------------------------------
#
# 5 orthogroups, header on row 2:
#   OG0001578  ModB (ATP-binding)                      K15497
#   OG0004364  ModC (permease)                         K15496
#   OG0002690  ModA / WtpA (substrate-binding)         K15495
#   OG0003263  molybdopterin-dependent oxidoreductase  no KO, BLASTp
#   OG0002851  argininosuccinate synthase              no KO, BLASTp

if (!file.exists(S23_XLSX)) stop("Supplementary Table S23 not found: ", S23_XLSX)

modabc_ogs <- read_excel(S23_XLSX, sheet = "S23A_ModABC_OGs", skip = 1)

stopifnot(all(c("OG", "gene", "KO", "component") %in% names(modabc_ogs)))
stopifnot(nrow(modabc_ogs) == 5L)

modabc_ogs <- modabc_ogs |>
  mutate(subunit = case_when(KO == "K15495" ~ "wtpA",
                             KO == "K15496" ~ "wtpB",
                             KO == "K15497" ~ "wtpC",
                             TRUE           ~ NA_character_))

stopifnot(sum(!is.na(modabc_ogs$subunit)) == 3L)

## Relabel `gene` and `component` from the KO, so every sheet written from
## modabc_ogs carries the names the manuscript uses. Added 2026-11-27.

wtp_label <- c(wtpA = "wtpA (K15495, substrate-binding)",
               wtpB = "wtpB (K15496, permease)",
               wtpC = "wtpC (K15497, ATP-binding)")

modabc_ogs <- modabc_ogs |>
  mutate(gene_sheet_original = gene,          # keep the old label for traceability
         gene      = if_else(is.na(subunit), gene,      unname(wtp_label[subunit])),
         component = if_else(is.na(subunit), component, unname(wtp_label[subunit])))

cat("  relabelled from KO:\n")
print(as.data.frame(modabc_ogs |> select(OG, KO, subunit, gene_sheet_original, gene)),
      row.names = FALSE)

## Factor levels for `gene`: the three transporter subunits in locus order
## (wtpA -> wtpB -> wtpC), then the two accessory orthogroups.
required_genes <- modabc_ogs |>
  arrange(factor(subunit, levels = c("wtpA", "wtpB", "wtpC")), gene) |>
  pull(gene)

cat("  modabc_ogs:", nrow(modabc_ogs), "orthogroups,",
    sum(!is.na(modabc_ogs$subunit)), "transporter subunits,",
    n_distinct(modabc_ogs$component), "components\n")

# Ancient Methanoregula MAGs.
# Last one is J3 Freshwater.
ANCIENT_MAGS <- c(
  "SRR27869079.16",
  "SRR27876588.5",
  "SRR27886065.1",
  "SRR27876589.7",
  "SRR27780274.12"
)

ancient_labels <- tibble(
  mag_stub = ANCIENT_MAGS,
  lineage = c("J1 Transient", "J1 Transient", "J1 Transient", "J1 Transient", "J3 Freshwater"),
  figure_label = c("J1; 792.5 cm", "J1; 793.5 cm", "J1; 798.5 cm", "J1; 794.5 cm", "J3; 769.5 cm")
)

# -------------------------------
# 2. Read OrthoFinder tables
# -------------------------------

og_wide <- read_tsv(OG_TSV, show_col_types = FALSE)
og_counts <- read_tsv(OG_COUNT, show_col_types = FALSE)

og_id_col <- names(og_counts)[1]
genome_cols <- setdiff(colnames(og_counts), c(og_id_col, "Total"))

stopifnot(!"Total" %in% genome_cols)

ancient_cols <- map_chr(ANCIENT_MAGS, function(x) {
  hit <- str_subset(genome_cols, fixed(x))
  if (length(hit) != 1) stop("Could not uniquely match ancient MAG stub: ", x)
  hit
})

modern_cols <- setdiff(genome_cols, ancient_cols)

message("Genome columns excluding Total: ", length(genome_cols))
message("Ancient MAGs: ", length(ancient_cols))
message("Modern references: ", length(modern_cols))

stopifnot(length(ancient_cols) == 5)
stopifnot(length(modern_cols) == 39)

# Protein -> orthogroup long table
protein_og <- og_wide |>
  pivot_longer(-Orthogroup, names_to = "genome", values_to = "proteins") |>
  filter(!is.na(proteins), proteins != "") |>
  mutate(protein = str_split(proteins, ",\\s*")) |>
  unnest(protein) |>
  mutate(protein = str_trim(protein)) |>
  select(Orthogroup, genome, protein)

# -------------------------------
# 4. Genome-wide presence/absence
# -------------------------------

pa <- og_counts |>
  filter(.data[[og_id_col]] %in% modabc_ogs$OG) |>
  select(all_of(c(og_id_col, genome_cols))) |>
  pivot_longer(-all_of(og_id_col), names_to = "genome", values_to = "n") |>
  mutate(
    present = n > 0,
    group = if_else(genome %in% ancient_cols, "ancient", "modern")
  ) |>
  left_join(modabc_ogs, by = setNames("OG", og_id_col)) |>
  mutate(
    gene = factor(gene, levels = required_genes)
  )

# Add modern reference metadata
## The key column is `accession` (e.g. "GB_GCA_002495055.1"). `ref_id` belongs to
ref_clean <- ref_meta |>
  mutate(acc_clean = str_remove(accession, "^(GB_|RS_)"))

modern_acc <- tibble(genome = modern_cols) |>
  mutate(acc_clean = str_extract(genome, "GC[AF]_[0-9]+\\.[0-9]+")) |>
  left_join(
    ref_clean |> select(acc_clean, use_for_absence, completeness, habitat),
    by = c("acc_clean" = "acc_clean")
  )

if (any(is.na(modern_acc$use_for_absence))) {
  print(modern_acc |> filter(is.na(use_for_absence)))
  stop("Some modern references are missing use_for_absence metadata.")
}

pa_hq <- pa |>
  left_join(modern_acc |> select(genome, use_for_absence, completeness, habitat), by = "genome") |>
  mutate(
    use_for_absence = if_else(group == "ancient", TRUE, use_for_absence),
    habitat = if_else(group == "ancient", "Ancient MAG", habitat)
  ) |>
  filter(use_for_absence)

# Component summary: all moderns and HQ moderns
component_summary_all <- pa |>
  group_by(component, gene, group) |>
  summarise(n_present = sum(present), n_total = n(), .groups = "drop") |>
  mutate(fraction = n_present / n_total)

component_summary_hq <- pa_hq |>
  group_by(component, gene, group) |>
  summarise(n_present = sum(present), n_total = n(), .groups = "drop") |>
  mutate(fraction = n_present / n_total)

# -------------------------------
# 5. Fisher tests: component-level and full transporter
# -------------------------------

fisher_component <- function(comp_name) {
  d <- pa_hq |> filter(component == comp_name)
  
  anc <- d |> filter(group == "ancient")
  mod <- d |> filter(group == "modern")
  
  ct <- matrix(
    c(
      sum(anc$present), sum(!anc$present),
      sum(mod$present), sum(!mod$present)
    ),
    nrow = 2,
    byrow = TRUE
  )
  
  ft <- fisher.test(ct)
  
  tibble(
    test = "Fisher exact",
    feature = comp_name,
    ancient = sprintf("%d/%d", sum(anc$present), nrow(anc)),
    modern_HQ = sprintf("%d/%d", sum(mod$present), nrow(mod)),
    odds_ratio = unname(ft$estimate),
    p = ft$p.value
  )
}

fisher_components <- map_dfr(unique(modabc_ogs$component), fisher_component)


operon_ogs <- modabc_ogs |>
  filter(!is.na(subunit)) |>
  pull(OG)
stopifnot(length(operon_ogs) == 3L)

full_operon <- og_counts |>
  filter(.data[[og_id_col]] %in% operon_ogs) |>
  select(all_of(c(og_id_col, genome_cols))) |>
  pivot_longer(-all_of(og_id_col), names_to = "genome", values_to = "n") |>
  group_by(genome) |>
  summarise(n_subunits = sum(n > 0), .groups = "drop") |>
  mutate(
    full_operon = n_subunits == 3,
    group = if_else(genome %in% ancient_cols, "ancient", "modern")
  ) |>
  left_join(modern_acc |> select(genome, use_for_absence, completeness, habitat), by = "genome") |>
  mutate(
    use_for_absence = if_else(group == "ancient", TRUE, use_for_absence),
    habitat = if_else(group == "ancient", "Ancient MAG", habitat)
  )

fo_hq <- full_operon |> filter(use_for_absence)

anc_full <- sum(fo_hq$full_operon[fo_hq$group == "ancient"])
anc_n    <- sum(fo_hq$group == "ancient")
mod_full <- sum(fo_hq$full_operon[fo_hq$group == "modern"])
mod_n    <- sum(fo_hq$group == "modern")

operon_ct <- matrix(
  c(anc_full, anc_n - anc_full, mod_full, mod_n - mod_full),
  nrow = 2,
  byrow = TRUE
)

operon_ft <- fisher.test(operon_ct)

fisher_operon <- tibble(
  test = "Fisher exact",
  feature = "Full ModABC transporter (ModA+ModB+ModC)",
  ancient = sprintf("%d/%d", anc_full, anc_n),
  modern_HQ = sprintf("%d/%d", mod_full, mod_n),
  odds_ratio = unname(operon_ft$estimate),
  p = operon_ft$p.value
)

# broken script 
# fisher_stats <- bind_rows(fisher_components, fisher_operon) |>
#   mutate(
#     p_bonferroni = pmin(p * n(), 1),
#     p_label = signif(p, 3),
#     p_bonferroni_label = signif(p_bonferroni, 3),
#     note = case_when(
#       feature == "Full ModABC transporter (ModA+ModB+ModC)" ~ "headline co-occurrence test",
#       str_detect(feature, "hypothetical") ~ "operon-adjacent; not independent of ModABC",
#       TRUE ~ "single-component test"
#     )
#   )

## ---- REPLACE -------

fisher_stats <- bind_rows(fisher_components, fisher_operon) |>
  mutate(
    ## Map on the KO accession. The Mod letters are the thing being fixed.
    feature = case_when(
      str_detect(feature, "^Full")  ~ "Full WtpABC transporter (wtpA+wtpB+wtpC)",
      str_detect(feature, "K15495") ~ "wtpA (K15495, substrate-binding)",
      str_detect(feature, "K15496") ~ "wtpB (K15496, permease)",
      str_detect(feature, "K15497") ~ "wtpC (K15497, ATP-binding)",
      TRUE                          ~ feature
    ),
    p_bonferroni       = pmin(p * n(), 1),   # n() = 6 features; see note above
    p_label            = signif(p, 3),
    p_bonferroni_label = signif(p_bonferroni, 3),
    ## Keyed on the presence of a transporter KO, not on the word "hypothetical":
    ## the two accessory orthogroups are named "MoCo oxidoreductase (no KO; ...)"
    ## and "Argininosuccinate synthase (no KO; ...)", so a "hypothetical" test
    ## silently labelled both as single-component tests. Fixed 2026-11-27.
    note = case_when(
      str_detect(feature, "^Full WtpABC")          ~ "headline co-occurrence test",
      str_detect(feature, "K1549[567]")            ~ "single-component test",
      TRUE ~ "operon-adjacent, no KO; not independent of wtpABC"
    )
  ) |>
  ## fisher.test()$estimate is Inf wherever a cell is 0, which Excel writes as
  ## "#NUM!". Nothing downstream reads odds_ratio (only set at L164 and L211).
  ## Dropping it here keeps both creation sites untouched.
  select(-odds_ratio)

## ---- end of replacement block ----------------------------------------------

## Report what will be written, in the same spirit as the rest of the script.
cat("\n=== S23F as it will be written ===\n")
print(as.data.frame(fisher_stats), row.names = FALSE)
cat("\n  rows            :", nrow(fisher_stats), " (expect 6)\n")
cat("  Bonferroni n    :", nrow(fisher_stats), " (p_bonferroni = p * n)\n")
cat("  odds_ratio gone :", !"odds_ratio" %in% names(fisher_stats), "\n")
cat("  Mod* labels left:", any(grepl("^Mod", fisher_stats$feature)), " (expect FALSE)\n")

# -------------------------------
# 6. Ancient MAG operon completeness
# -------------------------------
map_mag_stub <- function(x) {
  hits <- ANCIENT_MAGS[str_detect(x, fixed(ANCIENT_MAGS))]
  if (length(hits) == 0) NA_character_ else hits[1]
}

ancient_presence <- pa |>
  filter(group == "ancient") |>
  mutate(
    mag_stub = map_chr(genome, function(x) {
      hits <- ANCIENT_MAGS[str_detect(x, fixed(ANCIENT_MAGS))]
      if (length(hits) == 0) NA_character_ else hits[1]
    })
  ) |>
  left_join(ancient_labels, by = "mag_stub") |>
  select(genome, figure_label, lineage, gene, Orthogroup, KO, n, present)


ancient_operon_completeness <- pa |>
  ## Was `gene %in% c("ModA","ModB","ModC")` - see section 1b. Fixed 2026-11-27.
  filter(group == "ancient", !is.na(subunit)) |>
  mutate(mag_stub = map_chr(genome, map_mag_stub)) |>
  left_join(ancient_labels, by = "mag_stub") |>
  group_by(genome, figure_label, lineage) |>
  summarise(
    n_subunits = sum(present),
    recovered_subunits = paste(as.character(gene[present]), collapse = ";"),
    missing_or_not_recovered = paste(as.character(gene[!present]), collapse = ";"),
    complete_three_subunit_transporter = n_subunits == 3,
    .groups = "drop"
  )

# -------------------------------
# 7. Parse GFF and build synteny_long
# -------------------------------

parse_gff_cds <- function(gff_path) {
  genome <- str_remove(basename(gff_path), "\\.gff$")
  
  lines <- read_lines(gff_path)
  
  fasta_start <- which(str_detect(lines, "^##FASTA"))[1]
  if (!is.na(fasta_start)) {
    lines <- lines[1:(fasta_start - 1)]
  }
  
  lines <- lines[!str_starts(lines, "#") & nzchar(lines)]
  
  if (length(lines) == 0) {
    return(tibble())
  }
  
  df <- read_tsv(
    I(paste(lines, collapse = "\n")),
    col_names = c("contig", "src", "feat", "start", "end", "score", "strand", "frame", "attr"),
    show_col_types = FALSE,
    progress = FALSE
  )
  
  df |>
    filter(feat == "CDS") |>
    mutate(
      locus_tag = str_match(attr, "locus_tag=([^;]+)")[, 2],
      genome = genome
    ) |>
    arrange(contig, start) |>
    group_by(genome, contig) |>
    mutate(gene_idx = row_number()) |>
    ungroup() |>
    select(genome, contig, gene_idx, locus_tag, strand, start, end)
}

gff_files <- list.files(GFF_DIR, pattern = "\\.gff$", full.names = TRUE)
if (length(gff_files) == 0) stop("No GFF files found in: ", GFF_DIR)

all_cds <- map_dfr(gff_files, parse_gff_cds)

message("Parsed CDS: ", nrow(all_cds))
message("GFF genomes: ", n_distinct(all_cds$genome))

# Check GFF and OrthoFinder name consistency
miss_in_of  <- setdiff(unique(all_cds$genome), unique(protein_og$genome))
miss_in_gff <- setdiff(unique(protein_og$genome), unique(all_cds$genome))

if (length(miss_in_of) > 0) {
  warning("GFF genomes not in Orthogroups.tsv: ", paste(miss_in_of, collapse = ", "))
}

if (length(miss_in_gff) > 0) {
  message("Genomes in Orthogroups.tsv without local GFF: ", length(miss_in_gff))
}

all_cds_og <- all_cds |>
  left_join(
    protein_og |> select(locus_tag = protein, og_member = Orthogroup),
    by = "locus_tag"
  )

contig_max <- all_cds_og |>
  group_by(genome, contig) |>
  summarise(max_idx = max(gene_idx), .groups = "drop")

# Focal synteny around ModA only. This is the plotted locus.
## `gene` carries a descriptor - the value is "ModA / WtpA (substrate-binding)",
## not "ModA" - so the former `filter(gene == "ModA")` matched nothing and the
## stopifnot below always fired. Match on the KO accession instead: K15495 is
## unambiguous, whereas both "ModA" and "WtpA" appear in that one string.
## Fixed 2026-11-27.
modA_og <- modabc_ogs |> filter(KO == "K15495") |> pull(OG)
stopifnot(length(modA_og) == 1)

focal_loci <- all_cds_og |>
  filter(og_member == modA_og) |>
  select(
    focal_og = og_member,
    genome,
    contig,
    gene_idx,
    focal_tag = locus_tag,
    focal_strand = strand
  )

synteny_long <- focal_loci |>
  rowwise() |>
  mutate(offset = list(-2:2)) |>
  unnest(offset) |>
  mutate(neighbor_idx = gene_idx + offset) |>
  ungroup() |>
  left_join(contig_max, by = c("genome", "contig")) |>
  mutate(edge_truncated = neighbor_idx < 1 | neighbor_idx > max_idx) |>
  left_join(
    all_cds_og |>
      select(
        genome,
        contig,
        neighbor_idx = gene_idx,
        neighbor_tag = locus_tag,
        neighbor_strand = strand,
        neighbor_og = og_member
      ),
    by = c("genome", "contig", "neighbor_idx")
  ) |>
  left_join(
    modabc_ogs |> select(neighbor_og = OG, gene, KO, component),
    by = "neighbor_og"
  ) |>
  mutate(
    gene_label = case_when(
      edge_truncated ~ "contig edge",
      !is.na(gene) ~ as.character(gene),
      !is.na(neighbor_og) ~ "other",
      TRUE ~ "not detected"
    )
  ) |>
  select(
    focal_og, genome, contig, focal_tag, offset,
    neighbor_tag, neighbor_og, neighbor_strand,
    edge_truncated, gene, KO, component, gene_label
  )

# -------------------------------
# 8. Verification checks
# -------------------------------

j3_col <- ancient_cols[5]

j3_pa <- pa |>
  filter(genome == j3_col) |>
  select(gene, Orthogroup, n, present) |>
  arrange(gene)

j3_synteny <- synteny_long |>
  filter(genome == str_remove(j3_col, "\\.[0-9]+$") | str_detect(genome, "SRR27780274")) |>
  arrange(offset)

# The GFF genome name may or may not include the final bin suffix.
# Therefore use the SRR string in the check:
j3_synteny <- synteny_long |>
  filter(str_detect(genome, "SRR27780274")) |>
  arrange(offset)

print(j3_pa)
print(j3_synteny)

fo_summary <- fo_hq |>
  group_by(group) |>
  summarise(full_operon = sum(full_operon), n = n(), .groups = "drop")

print(fo_summary)

stopifnot(anc_full == 4)
stopifnot(anc_n == 5)
stopifnot(mod_full == 0)
stopifnot(mod_n == 31)

# -------------------------------
# 9. Supplementary Excel table
# -------------------------------

presence_wide <- pa |>
  mutate(value = if_else(present, "present", "not_recovered")) |>
  select(genome, group, gene, value) |>
  pivot_wider(names_from = gene, values_from = value)

operon_completeness_all <- full_operon |>
  mutate(
    denominator = case_when(
      group == "ancient" ~ "ancient_MAG",
      use_for_absence ~ "high_quality_modern_reference",
      TRUE ~ "low_quality_modern_reference"
    )
  ) |>
  select(genome, group, habitat, completeness, denominator, n_subunits, full_operon)

synteny_export <- synteny_long |>
  mutate(
    genome_type = if_else(genome %in% ancient_cols | str_detect(genome, "SRR"), "ancient_or_local", "modern_or_local")
  ) |>
  arrange(genome, contig, offset)



write_labeled_blocks <- function(wb, sheet, blocks) {
  r <- 1
  for (b in blocks) {
    if (is.character(b) && length(b) == 1) {
      writeData(wb, sheet, b, startRow = r)
      r <- r + 1
    } else {
      writeData(wb, sheet, b, startRow = r)
      r <- r + nrow(b) + 2
    }
  }
}

wb <- createWorkbook()

addWorksheet(wb, "S23a_ModABC_OGs")
writeData(wb, "S23a_ModABC_OGs", modabc_ogs)

addWorksheet(wb, "S23b_presence_absence_long")
writeData(wb, "S23b_presence_absence_long", pa)

addWorksheet(wb, "S23c_presence_absence_wide")
writeData(wb, "S23c_presence_absence_wide", presence_wide)

addWorksheet(wb, "S23d_operon_completeness")
writeData(wb, "S23d_operon_completeness", operon_completeness_all)

addWorksheet(wb, "S23e_ancient_summary")
writeData(wb, "S23e_ancient_summary", ancient_operon_completeness)

addWorksheet(wb, "S23f_fisher_stats")
writeData(wb, "S23f_fisher_stats", fisher_stats)

addWorksheet(wb, "S23g_synteny_ModA_window")
writeData(wb, "S23g_synteny_ModA_window", synteny_export)

addWorksheet(wb, "S23h_J3_checks")
write_labeled_blocks(wb, "S23h_J3_checks", list(
  "Genome-wide J3 presence/absence", j3_pa,
  "Synteny around J3 ModA", j3_synteny,
  "Full transporter summary", fo_summary
))

saveWorkbook(wb, "SupplementaryTables_S23_Methanoregula_ModABC.xlsx", overwrite = TRUE)

# -------------------------------
# 10. Supplementary heatmap: genome-wide presence/absence
# -------------------------------

plot_df <- pa_hq |>
  mutate(
    gene = factor(gene, levels = required_genes),
    genome_lab = if_else(
      group == "ancient",
      str_extract(genome, "SRR[0-9]+\\.[0-9]+"),
      str_extract(genome, "GC[AF]_[0-9]+\\.[0-9]+")
    ),
    habitat = if_else(group == "ancient", "Ancient MAG", habitat)
  )

genome_order <- plot_df |>
  distinct(genome_lab, group, habitat) |>
  arrange(group != "ancient", habitat, genome_lab) |>
  pull(genome_lab)

p_heat <- plot_df |>
  mutate(genome_lab = factor(genome_lab, levels = rev(genome_order))) |>
  ggplot(aes(x = gene, y = genome_lab, fill = present)) +
  geom_tile(colour = "grey85", linewidth = 0.3) +
  scale_fill_manual(
    values = c(`TRUE` = "#2166ac", `FALSE` = "grey92"),
    labels = c(`TRUE` = "present", `FALSE` = "not recovered"),
    name = NULL
  ) +
  facet_grid(
    group ~ .,
    scales = "free_y",
    space = "free_y",
    labeller = labeller(group = c(ancient = "Ancient MAGs", modern = "Modern refs (HQ)"))
  ) +
  labs(x = NULL, y = NULL) +
  theme_minimal(base_size = 12) +
  theme(
    panel.grid = element_blank(),
    panel.border = element_rect(colour = "grey70", fill = NA, linewidth = 0.4),
    axis.text.x = element_text(angle = 45, hjust = 1, size = 12),
    axis.text.y = element_text(size = 12),
    strip.text.y = element_text(angle = 0),
    legend.position = "top"
  )

ggsave(file.path(FIG_DIR, "FigSx_ModABC_presence_heatmap.svg"), p_heat, width = 6, height = 9)
ggsave(file.path(FIG_DIR, "FigSx_ModABC_presence_heatmap.png"), p_heat, width = 6, height = 9, dpi = 300)

# -------------------------------
# 11. Figure 4B: ancient synteny panel
# -------------------------------

if (!exists("theme_fig")) {
  theme_fig <- theme_minimal(base_size = 11) +
    theme(
      panel.grid = element_blank(),
      panel.border = element_rect(colour = "grey70", fill = NA, linewidth = 0.4)
    )
}

col_modA  <- "#2C7BB6"
col_modB  <- "#74ADD1"
col_modC  <- "#ABD9E9"
col_unk   <- "#D9EF8B"
col_other <- "grey80"

fig_gene_meta <- tibble(
  gene_label = c("ModA", "ModB", "ModC", "Unknown-1", "Unknown-2", "other"),
  plot_label = c(
    "ModA\n(K15495)",
    "ModB\n(K15497)",
    "ModC\n(K15496)",
    "unknown-1",
    "unknown-2",
    "other"
  ),
  fill_col = c(col_modA, col_modB, col_modC, col_unk, col_unk, col_other)
)

# Build the plotting rows from actual synteny_long for the five ancient MAGs.
# Then recode the inverted J1 798.5 cm row to canonical visual orientation.
ancient_synteny <- synteny_long |>
  filter(str_detect(genome, "SRR27869079|SRR27876588|SRR27876589|SRR27886065|SRR27780274")) |>
  mutate(
    srr = str_extract(genome, "SRR[0-9]+"),
    genome_label = recode(
      srr,
      "SRR27869079" = "J1; 792.5 cm",
      "SRR27876588" = "J1; 793.5 cm",
      "SRR27876589" = "J1; 794.5 cm",
      "SRR27886065" = "J1; 798.5 cm",
      "SRR27780274" = "J3; 769.5 cm"
    ),
    genome_label = factor(
      genome_label,
      levels = c("J1; 792.5 cm", "J1; 793.5 cm", "J1; 794.5 cm", "J1; 798.5 cm", "J3; 769.5 cm")
    ),
    plot_gene = case_when(
      edge_truncated ~ "contig edge",
      gene %in% c("ModA", "ModB", "ModC", "Unknown-1", "Unknown-2") ~ as.character(gene),
      !is.na(neighbor_og) ~ "other",
      TRUE ~ "not detected"
    )
  )

# Keep only non-edge genes as rectangles
locus_df <- ancient_synteny |>
  filter(plot_gene != "contig edge", plot_gene != "not detected") |>
  transmute(
    genome_label,
    offset,
    gene_label = plot_gene,
    strand = neighbor_strand
  ) |>
  left_join(fig_gene_meta, by = "gene_label")

stopifnot(!any(is.na(locus_df$plot_label)))
stopifnot(!any(is.na(locus_df$fill_col)))

# edge_df <- ancient_synteny |>
#   filter(plot_gene == "contig edge") |>
#   transmute(genome_label, offset, label = "contig\nedge")

edge_df <- synteny_long %>%
  filter(edge_truncated) %>%
  mutate(genome_label = recode(str_extract(genome, "SRR[0-9]+"),
                               "SRR27780274" = "J3; 769.5 cm", "SRR27869079" = "J1; 792.5 cm",
                               "SRR27876588" = "J1; 793.5 cm", "SRR27876589" = "J1; 794.5 cm",
                               "SRR27886065" = "J1; 798.5 cm")) %>%
  mutate(genome_label = factor(genome_label, levels = levels(locus_df$genome_label))) %>%
  transmute(genome_label, offset, label = "contig\nedge")

edge_df   # verify: J1;793.5 at -2 AND J3;769.5 at +2  (2 rows)

# backbone_df <- tibble(
#   genome_label = factor(levels(locus_df$genome_label), levels = levels(locus_df$genome_label)),
#   xmin = -2.55,
#   xmax =  2.55
# )

# Draw backbone to the true extent per MAG (including edge positions)
backbone_df <- bind_rows(locus_df, edge_df %>% rename(gene_label = label)) %>%
  group_by(genome_label) %>%
  summarise(xmin = min(offset) - 0.55, xmax = max(offset) + 0.55, .groups = "drop")

inversion_df <- tibble(
  genome_label = factor("J1; 798.5 cm", levels = levels(locus_df$genome_label)),
  x = 0,
  y = 0.48,
  label = "locus strand-inverted (+)"
)

panel_B <- ggplot() +
  geom_segment(
    data = backbone_df,
    aes(x = xmin, xend = xmax, y = 0, yend = 0),
    colour = "grey60",
    linewidth = 0.5
  ) +
  geom_rect(
    data = locus_df,
    aes(
      xmin = offset - 0.42,
      xmax = offset + 0.42,
      ymin = -0.28,
      ymax = 0.28,
      fill = fill_col
    ),
    colour = "grey20",
    linewidth = 0.3
  ) +
  scale_fill_identity(
    guide = "legend",
    name = NULL,
    breaks = c(col_modA, col_modB, col_modC, col_unk, col_other),
    labels = c(
      "ModA (K15495, substrate-binding)",
      "ModB (K15497, ATP-binding)",
      "ModC (K15496, permease)",
      "Hypothetical (unknown-1/2)",
      "Other gene"
    )
  ) +
  geom_segment(
    data = locus_df,
    aes(
      x = if_else(strand == "+", offset + 0.37, offset - 0.37),
      xend = if_else(strand == "+", offset + 0.52, offset - 0.52),
      y = 0,
      yend = 0
    ),
    arrow = arrow(length = unit(0.13, "cm"), type = "closed"),
    colour = "grey10",
    linewidth = 0.35
  ) +
  geom_text(
    data = locus_df,
    aes(x = offset, y = 0, label = plot_label),
    size = 3,
    colour = "grey10",
    lineheight = 0.88
  ) +
  geom_text(
    data = edge_df,
    aes(x = offset, y = 0, label = label),
    size = 2.2,
    colour = "grey55",
    fontface = "italic"
  ) +
  geom_text(
    data = inversion_df,
    aes(x = x, y = y, label = label),
    size = 2.0,
    colour = "grey40",
    fontface = "italic"
  ) +
  facet_wrap(~ genome_label, ncol = 1, strip.position = "left") +
  scale_x_continuous(
    breaks = c(-2, -1, 0, 1, 2),
    labels = c("-2", "-1", "0\n(ModA)", "+1", "+2"),
    limits = c(-2.8, 2.8)
  ) +
  labs(x = "Gene position relative to ModA (OG0002690)", y = NULL) +
  theme_fig +
  theme(
    axis.text.y = element_blank(),
    axis.text.x = element_text(size = 12),
    axis.title.x = element_text(size = 12),
    axis.ticks.y = element_blank(),
    strip.text.y.left = element_text(
      angle = 0,
      hjust = 1,
      size = 12,
      colour = "grey20",
      margin = margin(r = 6)
    ),
    panel.spacing = unit(0.5, "cm"),
    legend.position = "bottom",
    legend.text = element_text(size = 9),
    legend.key.size = unit(0.35, "cm"),
    plot.margin = margin(t = 5, r = 10, b = 5, l = 80)
  )

ggsave(file.path(FIG_DIR, "Fig4B_Methano_ModABC_synteny.svg"), panel_B, width = 7, height = 5)
ggsave(file.path(FIG_DIR, "Fig4B_Methano_ModABC_synteny.png"), panel_B, width = 7, height = 5, dpi = 300)

print(panel_B)

# -------------------------------
# 12. Console summary for manuscript
# -------------------------------

message("\n--- Manuscript-critical summary ---")
print(ancient_operon_completeness)
print(fo_summary)
print(fisher_operon)


OUT_DIR <- "../2551_Tables/orthofinder_results/Methanoregula/output"
per_protein_blast <- read_csv(file.path(OUT_DIR, "blast_per_protein_summary.csv"),
                              show_col_types = FALSE)

operon_ogs <- c(ModB="OG0001578", ModC="OG0004364", ModA="OG0002690",
                `flank-1`="OG0003263", `flank-2`="OG0002851")

# ---- 1. Clean enzyme name from the BLAST title (strip [organism], accessions) ----
clean_annot <- function(x) {
  x %>%
    str_remove("\\s*\\[[^]]*\\]") %>%        # drop [Methanoregula ...]
    str_remove("^\\S+\\s") %>%               # drop leading accession if present
    str_squish() %>%
    str_to_lower()
}

# ---- 2. Per-OG consensus annotation: modal hit across ALL proteins in the OG ----
og_annot <- per_protein_blast %>%
  filter(Orthogroup %in% operon_ogs, !no_hit) %>%
  mutate(annot = clean_annot(top_stitle)) %>%
  group_by(Orthogroup) %>%
  summarise(
    n_proteins        = n(),
    n_no_hit          = sum(no_hit),
    consensus_annot   = names(sort(table(annot), decreasing = TRUE))[1],
    consensus_frac    = max(table(annot)) / n(),           # how dominant is the modal call?
    n_distinct_annot  = n_distinct(annot),
    median_top_pident = round(median(top_pident, na.rm = TRUE), 1),
    is_methanoregula  = mean(str_detect(str_to_lower(top_stitle), "methanoregula")) ,
    .groups = "drop"
  ) %>%
  mutate(
    gene_label = names(operon_ogs)[match(Orthogroup, operon_ogs)],
    KO_assigned = Orthogroup %in% c("OG0001578","OG0004364","OG0002690"),  # A/B/C had KOs
    annotation_confident = consensus_frac >= 0.6 & n_no_hit == 0
  )

print(og_annot, width = Inf)

per_protein_blast %>%
  filter(Orthogroup == "OG0003263", !no_hit) %>%
  count(annot = clean_annot(top_stitle), sort = TRUE) %>%
  mutate(pct = round(100*n/sum(n),1)) %>%
  print()





OUT_DIR <- "../2551_Tables/orthofinder_results/Methanoregula/output"
per_protein_blast <- read_csv(file.path(OUT_DIR, "blast_per_protein_summary.csv"),
                              show_col_types = FALSE)

operon_ogs <- c(ModB="OG0001578", ModC="OG0004364", ModA="OG0002690",
                `flank-1`="OG0003263", `flank-2`="OG0002851")

# ---- FIXED annotation cleaner: strip [organism] + accession ONLY, keep enzyme name ----
clean_annot <- function(x) {
  x %>%
    str_remove("\\s*\\[[^]]*\\]") %>%                 # drop [Methanoregula ...]
    str_remove("^(sp\\||ref\\||gb\\||[A-Z]{2}_?\\d[\\w.]*\\|?)\\s*") %>%  # drop leading accession token only
    str_remove("^(MULTISPECIES:\\s*)") %>%
    str_squish() %>% str_to_lower()
}

# ---- diagnose why ModB/ModC dropped (run this, don't skip) ----
cat("Proteins per operon OG in per_protein_blast:\n")
per_protein_blast %>% filter(Orthogroup %in% operon_ogs) %>%
  count(Orthogroup, no_hit) %>% print()

# ---- consensus annotation, keeping ALL five OGs even if all-no_hit ----
og_annot <- tibble(Orthogroup = unname(operon_ogs),
                   gene_label = names(operon_ogs)) %>%
  left_join(
    per_protein_blast %>%
      filter(Orthogroup %in% operon_ogs) %>%
      mutate(annot = if_else(no_hit, NA_character_, clean_annot(top_stitle))) %>%
      group_by(Orthogroup) %>%
      summarise(
        n_proteins        = n(),
        n_no_hit          = sum(no_hit),
        consensus_annot   = if (all(is.na(annot))) "no nr homolog"
        else names(sort(table(annot), decreasing = TRUE))[1],
        consensus_frac    = if (all(is.na(annot))) 0
        else max(table(annot)) / sum(!is.na(annot)),
        median_top_pident = round(median(top_pident[!no_hit], na.rm = TRUE), 1),
        pct_hits_Methanoregula = round(100*mean(
          str_detect(str_to_lower(top_stitle), "methanoregula"), na.rm=TRUE)),
        .groups = "drop"
      ),
    by = "Orthogroup"
  ) %>%
  mutate(
    KO_assigned = Orthogroup %in% c("OG0001578","OG0004364","OG0002690"),
    annotation_confident = consensus_frac >= 0.6 & n_no_hit == 0
  )
print(og_annot, width = Inf)


library(tidyverse); library(openxlsx)
WB_PATH <- "../../Manuscript/2551_Tables/SupplementaryTables_S23_Methanoregula_ModABC.xlsx"

# ---- diagnose ModB/ModC NA (run first) ----
cat("OGs present in per_protein_blast:\n"); print(sort(unique(per_protein_blast$Orthogroup)))
cat("\nIf ModB(OG0001578)/ModC(OG0004364) absent => BLAST was run on no-KO OGs only (expected).\n")

wb <- loadWorkbook(WB_PATH)

# ---- S23a: FIXED — column is 'gene', not 'gene_name' ----
s23a <- read.xlsx(wb, "S23a_ModABC_OGs")
cat("\nS23a columns:", paste(names(s23a), collapse=", "), "\n")   # confirm: OG, gene, KO, component
s23a <- s23a %>%
  mutate(
    gene = case_when(
      OG == "OG0002690" ~ "ModA / WtpA (substrate-binding)",
      OG == "OG0001578" ~ "ModB (ATP-binding)",
      OG == "OG0004364" ~ "ModC (permease)",
      OG == "OG0003263" ~ "molybdopterin-dependent oxidoreductase",
      OG == "OG0002851" ~ "argininosuccinate synthase",
      TRUE ~ gene),
    component = case_when(
      OG == "OG0002690" ~ "WtpA-type tungstate/molybdate substrate-binding (K15495)",
      OG == "OG0003263" ~ "MoCo oxidoreductase (no KO; BLASTp-annotated, 100% Methanoregula)",
      OG == "OG0002851" ~ "Argininosuccinate synthase (no KO; BLASTp-annotated; likely incidental)",
      TRUE ~ component),
    annotation_source = if_else(OG %in% c("OG0003263","OG0002851"), "BLASTp vs nr", "KofamScan (KO)"))
removeWorksheet(wb, "S23a_ModABC_OGs"); addWorksheet(wb, "S23a_ModABC_OGs")
writeData(wb, "S23a_ModABC_OGs", s23a)

# ---- S23i: flanking-gene annotation (2 flanks only, self-documenting) ----
s23i <- og_annot %>%
  filter(gene_label %in% c("flank-1","flank-2")) %>%
  transmute(Orthogroup, operon_position = gene_label, KO_assigned,
            functional_annotation = consensus_annot,
            annotation_confidence = round(consensus_frac, 2),
            n_proteins, n_no_hit, median_top_pident, pct_hits_Methanoregula)
for (nm in c("S23i_hypothetical_BLAST","S23i_flanking_gene_annotation"))
  if (nm %in% names(wb)) removeWorksheet(wb, nm)
addWorksheet(wb, "S23i_flanking_gene_annotation")
writeData(wb, "S23i_flanking_gene_annotation", s23i)

# ---- S23_README: legend sheet (ISME requires this for multi-sheet supp) ----
readme <- tribble(
  ~Sheet, ~Description,
  "S23a_ModABC_OGs",              "Operon orthogroups: OG, gene, KO, functional annotation, source",
  "S23b_presence_absence_long",  "Per-genome ModABC gene presence/absence (long format)",
  "S23c_presence_absence_wide",  "Per-genome ModABC gene presence/absence (wide matrix)",
  "S23d_operon_completeness",    "Per-MAG subunit recovery (ModA/B/C) and full-operon status",
  "S23e_ancient_summary",        "Summary of the 5 ancient Methanoregula MAGs",
  "S23f_fisher_stats",           "Fisher's exact enrichment: ancient vs 31 HQ modern refs, per component + full operon, Bonferroni-corrected",
  "S23g_synteny_ModA_window",    "±2 gene synteny window around ModA per MAG (incl. contig edges)",
  "S23h_J3_checks",              "J3 MAG: genome-wide vs syntenic presence reconciliation",
  "S23i_flanking_gene_annotation","BLASTp annotation of the two no-KO flanking genes (MoCo oxidoreductase; argininosuccinate synthase)"
)
if ("S23_README" %in% names(wb)) removeWorksheet(wb, "S23_README")
addWorksheet(wb, "S23_README"); writeData(wb, "S23_README", readme)
# move README to front
worksheetOrder(wb) <- c(which(names(wb)=="S23_README"), setdiff(seq_along(names(wb)), which(names(wb)=="S23_README")))

saveWorkbook(wb, WB_PATH, overwrite = TRUE)
cat("\n✅ Updated S23a (gene col), S23i, added S23_README. Sheets:\n"); print(names(wb))
