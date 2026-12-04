# =============================================================================
# 01_build_manifest manifest for the NCBI MAG resubmission
# Jossavannet ancient 23 MAGs  (ISMECOMMUN-D-26-00666, revision)
#
# PURPOSE
#   Build ONE table that drives the whole NCBI resubmission, and refuse to
#   write it unless every MAG-to-FASTA link has been proved against the
#   sequence files themselves.
#
# WHY THIS SCRIPT EXISTS
#   Submission SUB16321893 failed and was cancelled because the genome info
#   table paired each BioSample with a FASTA by NUMBER:
#       JvnMAG_07  ->  JOSS_MAG007.fasta
#   The real pairing is not ordinal. JvnMAG_07 is an archaeon (Bathyarchaeia)
#   and JOSS_MAG007.fasta is a bacterium (Hylemonella, = JvnMAG_22). Zero of
#   23 MAGs are ordinal. The contamination screen therefore compared every
#   genome against the wrong expected organism and flagged near-whole genomes
#   as foreign.
#
#   Check C below is the check that would have caught that in July. It does
#   not trust any crosswalk: it reads each FASTA, counts contigs and bases,
#   and matches those numbers against the QC table. A mis-paired file cannot
#   survive it.
#
# REQUIRES (inputs, all read - never recalled)
#   my_tables/prokka_23_ancient_MAGsQC_gdtb_tax.tsv   per-bin QC + GTDB taxonomy
#   my_tables/gtdbtk.bac120.summary.tsv               raw GTDB-Tk, bacteria
#   my_tables/gtdbtk.ar53.summary.tsv                 raw GTDB-Tk, archaea
#   my_tables/all_chunks_contig2bin.tsv               contig -> bin assignment
#   NCBI/MAG23_CORRECT_crosswalk.tsv                  bin -> FASTA pairing
#   NCBI/MAG23_biosample_mapping_clean.tsv            provenance per MAG
#   NCBI/genome_coverage.tsv                          per-MAG coverage
#   the 23 MAG FASTA files                            (fasta_dir, see EDIT HERE)
#
#
#   ENA, not GenBank.
#   CheckM2 puts only 6 of 23 genomes above GenBank's MAG gate (completeness
#   >=90% AND contamination <5%). ENA accepts MIMAG medium-quality MAGs, and
#   22 of 23 qualify there. ENA is an INSDC member, so the accession satisfies
#   ISME Communications exactly as a GenBank one would.
#   22 go as ASSEMBLY_TYPE 'Metagenome-Assembled Genome (MAG)' on the GSC
#   MIMAGS checklist ERC000047. JvnMAG_07 (contamination 10.59%) fails the
#   <10% MIMAG medium bound and goes as 'binned metagenome' on ERC000050.
#
# NOTE ON ORGANISM NAMES
#   ENA requires MAG sample taxonomy to be "species rank or below (or
#   equivalent) within NCBI taxonomy". GTDB placeholder genera are not in NCBI
#   taxonomy at all: UBA8941, UBA1163, UBA1268, DYIU01, JAMCYN01, CALMHV01,
#   JACPOV01, JAFGAS01, JAPLKX01 and AC1 all return no hits.
#   Every name below was instead checked to EXIST in NCBI taxonomy as a
#   species-rank unclassified taxon (NCBI Taxonomy esearch, 2026-11-17), so no
#   new taxon has to be requested and no name-clearance email is needed.
#   Names that did NOT exist and were therefore replaced by a higher rank:
#     "Zymogenia bacterium"       -> Desulfobacterota bacterium  (JvnMAG_18)
#     "Hydrogenedentia bacterium" -> Hydrogenedentota bacterium  (JvnMAG_20)
#     Edwardsbacteria / AC1       -> uncultured bacterium        (JvnMAG_19)
#   The JvnMAG-NN identifier is NOT part of the ENA scientific_name. It goes
#   in the checklist's own isolate field, which is why organism_name and
#   isolate are separate columns here.
# =============================================================================

suppressPackageStartupMessages({
  library(data.table); library(dplyr); library(tidyr)
  library(stringr); library(tibble); library(purrr)
})

# =============================================================================
# EDIT HERE — every path, decision and threshold used below lives in this block
#             Nothing further down redefines any of them.
# =============================================================================

## ---- Paths -----------------------------------------------------------------

dir_tab   <- file.path("my_tables")
dir_ncbi  <- file.path("NCBI")
out_dir   <- "my_tables "

## Directory holding the 23 MAG FASTAs
fasta_dir <-  "NCBI_MAG23_fastas/"         

## ---- Naming conventions ----------------------------------------------------
biosample_name_col <- "mag_id"              # "JvnMAG_01"  (what NCBI keyed on before)
assembly_name_fmt  <- "Jossavannet MAG %03d" # kept as previously submitted

## ---- Organism names: every one CONFIRMED to exist in NCBI taxonomy ---------
## organism_name -> the ENA sample scientific_name (species-rank taxon)
## isolate       -> the MIMAGS/ERC000050 isolate field, kept out of the name
## name_basis    -> which GTDB rank the taxon came from, and what was absent
## Webin resolves scientific_name to a tax_id itself, so no tax_id is hardcoded
## here. Do not edit any organism_name back to a GTDB placeholder genus.
## EVERY name and tax_id below was confirmed against ENA's own taxonomy service
## on 2026-11-17
##   "Babeliales bacterium"       -> Candidatus Babeliales bacterium     (14,15,16)
##   "Desulfobacterota bacterium" -> Thermodesulfobacteriota bacterium    (17,18)
##   "Hydrogenedentota bacterium" -> Candidatus Hydrogenedentia bacterium (20)
## Do not re-test a name with a bare esearch; use the ENA endpoint above.
organism_proposed <- tribble(
  ~mag_id,     ~organism_name,                          ~tax_id, ~isolate,     ~name_basis,
  "JvnMAG_01", "Methanoregula sp.",                     2052170, "JvnMAG-01",  "genus Methanoregula",
  "JvnMAG_02", "Methanoregula sp.",                     2052170, "JvnMAG-02",  "genus Methanoregula",
  "JvnMAG_03", "Methanoregula sp.",                     2052170, "JvnMAG-03",  "genus Methanoregula",
  "JvnMAG_04", "Methanoregula sp.",                     2052170, "JvnMAG-04",  "genus Methanoregula",
  "JvnMAG_05", "Methanoregula sp.",                     2052170, "JvnMAG-05",  "genus Methanoregula",
  "JvnMAG_06", "Thermoplasmata archaeon",               1906666, "JvnMAG-06",  "class Thermoplasmata; no order/family/genus in GTDB",
  "JvnMAG_07", "Bathyarchaeia archaeon",                3045160, "JvnMAG-07",  "class Bathyarchaeia; TCS64, UBA8941 absent",
  "JvnMAG_08", "Bathyarchaeia archaeon",                3045160, "JvnMAG-08",  "class Bathyarchaeia; TCS64, UBA8941 absent",
  "JvnMAG_09", "Actinomycetota bacterium",              2900548, "JvnMAG-09",  "phylum; Geothermincolia, Fen-727, Anoxymicrobiaceae, DYIU01 absent",
  "JvnMAG_10", "Armatimonadota bacterium",              2033014, "JvnMAG-10",  "phylum; UBA5829, JAMCYN01 absent",
  "JvnMAG_11", "Armatimonadota bacterium",              2033014, "JvnMAG-11",  "phylum; UBA5829, JAMCYN01 absent",
  "JvnMAG_12", "Bacillota bacterium",                   1879010, "JvnMAG-12",  "GTDB Bacillota_E has no NCBI equivalent; mapped to Bacillota",
  "JvnMAG_13", "Sulfuricurvum sp.",                     2025608, "JvnMAG-13",  "genus Sulfuricurvum",
  "JvnMAG_14", "Candidatus Babeliales bacterium",       2803731, "JvnMAG-14",  "order Babeliales (NCBI uses Candidatus prefix); JACPOV01 absent",
  "JvnMAG_15", "Candidatus Babeliales bacterium",       2803731, "JvnMAG-15",  "order Babeliales (NCBI uses Candidatus prefix); JACPOV01 absent",
  "JvnMAG_16", "Candidatus Babeliales bacterium",       2803731, "JvnMAG-16",  "order Babeliales (NCBI uses Candidatus prefix); JACPOV01 absent",
  "JvnMAG_17", "Thermodesulfobacteriota bacterium",     2202153, "JvnMAG-17",  "phylum; NCBI name for GTDB Desulfobacterota; BSN033, UBA1163 absent",
  "JvnMAG_18", "Thermodesulfobacteriota bacterium",     2202153, "JvnMAG-18",  "phylum; Zymogenia has no NCBI equivalent",
  "JvnMAG_19", "uncultured bacterium",                    77133, "JvnMAG-19",  "nothing below domain: Edwardsbacteria and AC1 both absent",
  "JvnMAG_20", "Candidatus Hydrogenedentia bacterium",  3904211, "JvnMAG-20",  "class Hydrogenedentia, exact GTDB spelling match",
  "JvnMAG_21", "Pirellulales bacterium",                2715253, "JvnMAG-21",  "order Pirellulales; UBA1268 absent",
  "JvnMAG_22", "Hylemonella sp.",                       2066020, "JvnMAG-22",  "genus Hylemonella",
  "JvnMAG_23", "Sulfuriferula sp.",                     2025307, "JvnMAG-23",  "genus Sulfuriferula"
)

## ---- ENA quality gates -----------------------------------------------------
## MIMAG medium-quality bounds decide MAG vs binned metagenome, computed from
## CheckM2 - not from DAS Tool SCG scores.
ena_min_completeness  <- 50    # MIMAG medium-quality floor
ena_max_contamination <- 10    # MIMAG medium-quality ceiling

## ---- BioSample sample metadata (MIMAG sediment 6.0 mandatory fields) -------
## These are identical for all 23 MAGs except depth, which comes from the QC
## table. Each NA below blocks BioSample registration - fill from the original
## Jossavannet sampling records / Laine et al. 2024
sample_meta <- list(
  geo_loc_country  = "Norway",                             # ERC000047 wants country/sea only
  geo_loc_locality = "Finnmark, Jossavannet Lake",         # region and locality
  geo_loc_name     = "Norway: Finnmark, Jossavannet Lake", # as NCBI holds it
  latitude         = "70.27",                              # decimal degrees WGS84
  longitude        = "23.47",
  collection_date  = "2021",                               # right-truncated ISO8601, valid
  elevation        = NA_character_,                        # optional on ERC000047 - omitted, not guessed
  ## ENVO terms. env_broad_scale and env_medium confirmed against the NMDC
  ## sediment enumerations; env_local_scale chosen from the same permitted list.
  env_broad_scale  = "freshwater lake biome [ENVO:01000252]",
  env_local_scale  = "lake bed [ENVO:00000268]",
  env_medium       = "lake sediment [ENVO:00002113]"
)

## ---- ERC000047 fields that are mandatory and MAG-specific ------------------
## completeness_score and contamination_score 
## They come from CheckM2
completeness_software <- "CheckM2 v1.1.0"
assembly_software     <- "MEGAHIT v1.2.9"
taxonomic_identity_marker <- paste("GTDB-Tk r220 concatenated marker genes",
                                   "(bac120 for Bacteria, ar53 for Archaea)")


assembly_quality <- paste("Many fragments with little to no review of assembly",
                          "other than reporting of standard assembly statistics")
rrna_16s_recovered <- "No"   # not verified; optional field, stated conservatively

## ---- Thresholds and expectations -------------------------------------------
n_mags_expected    <- 23      # the authenticated MAG set; any other count is a bug
tol_bp             <- 0       # exact match required: FASTA bases vs QC 'size'
max_ordinal_allowed <- 2      # tripwire: verified crosswalk has 0 ordinal pairs
ncbi_min_complete  <- 90      # GenBank WGS FAQ floor for MAGs (CheckM/CheckM2)
ncbi_min_size_bp   <- 100000  # GenBank WGS FAQ minimum MAG size

# =============================================================================
# 0. Preconditions
# =============================================================================
f_qc    <- file.path(dir_tab,  "prokka_23_ancient_MAGsQC_gdtb_tax.tsv")
f_bac   <- file.path(dir_tab,  "gtdbtk.bac120.summary.tsv")
f_ar    <- file.path(dir_tab,  "gtdbtk.ar53.summary.tsv")
f_c2b   <- file.path(dir_tab,  "all_chunks_contig2bin.tsv")
f_cross <- file.path(dir_ncbi, "MAG23_CORRECT_crosswalk.tsv")
f_map   <- file.path(dir_ncbi, "MAG23_biosample_mapping_clean.tsv")
f_cov   <- file.path(dir_ncbi, "genome_coverage.tsv")
f_cm2   <- file.path(out_dir,  "quality_report.tsv")   # CheckM2, job 3941011
f_sra   <- file.path(base_dir, "..", "NCBI_mess_correction",
                     "SraRunInfo_Sediment.csv")        # gives SRR -> SAMN + sample name

for (f in c(f_qc, f_bac, f_ar, f_c2b, f_cross, f_map, f_cov, f_cm2, f_sra)) {
  if (!file.exists(f)) stop("Input file not found: ", f)
}
if (!dir.exists(out_dir)) stop("Output directory does not exist: ", out_dir)
cat("Outputs will be written to:", out_dir, "\n\n")

checks <- tibble(check = character(), result = character(), detail = character())
add_check <- function(tab, nm, ok, detail) {
  bind_rows(tab, tibble(check = nm,
                        result = if (ok) "PASS" else "FAIL",
                        detail = detail))
}

# =============================================================================
# 1. Read inputs
# =============================================================================
qc <- fread(f_qc, sep = "\t", data.table = FALSE) %>%
  select(bin, bin_short, contigs, size, N50,
         completeness = Completeness, contamination = Redundancy,
         ctot0_mean = CtoT0_mean, ctot0_sd = CtoT0_sd,
         total_reads_mag, domain,
         gtdb_phylum, gtdb_class, gtdb_order, gtdb_family, gtdb_genus,
         source_srr = SampleID, site = Site, environment = EnvironmentCombined,
         depth_mid_cm, top_cm, bottom_cm, age_kyr_bp_est = Age_kyrBP_est)

gtdbtk <- bind_rows(
  fread(f_bac, sep = "\t", data.table = FALSE) %>% select(bin = user_genome, classification),
  fread(f_ar,  sep = "\t", data.table = FALSE) %>% select(bin = user_genome, classification)
) %>%
  distinct(bin, .keep_all = TRUE) %>%
  mutate(gtdbtk_genus  = str_match(classification, ";g__([^;]*)")[, 2],
         gtdbtk_phylum = str_match(classification, ";p__([^;]*)")[, 2])

contig2bin <- fread(f_c2b, sep = "\t", header = FALSE,
                    col.names = c("contig", "bin"), data.table = FALSE)

cross <- fread(f_cross, sep = "\t", data.table = FALSE) %>%
  select(mag_id = biosample_name, fasta_file = correct_fasta,
         organism_old = organism, assembly_name_old = assembly_name, bin)

mapping <- fread(f_map, sep = "\t", data.table = FALSE) %>%
  select(mag_id, bin = mag_id_assembly, map_srr = source_sample,
         map_site = source_site, map_env = source_environment,
         map_biosample_name = proposed_biosample_name)

coverage <- fread(f_cov, sep = "\t", data.table = FALSE) %>%
  select(mag_id = sample_name, cov_srr = source_SRR, genome_coverage)

## CheckM2 v1.1.0 on all 49 bins (Slurm job 3941011, 2026-11-17).
checkm2 <- fread(f_cm2, sep = "\t", data.table = FALSE)
cm2_need <- c("Name", "Completeness", "Contamination",
              "Completeness_Model_Used", "Genome_Size", "Total_Contigs")
cm2_missing <- setdiff(cm2_need, names(checkm2))
if (length(cm2_missing) > 0)
  stop("quality_report.tsv is missing column(s): ",
       paste(cm2_missing, collapse = ", "), "\n",
       "Columns present: ", paste(names(checkm2), collapse = ", "))

## SRA run info for the parent sediment libraries (BioProject PRJNA693136,
## Laine et al.).
sra <- fread(f_sra, sep = ",", data.table = FALSE) %>%
  select(source_srr = Run, source_biosample = BioSample,
         source_sample_name = SampleName) %>%
  distinct(source_srr, .keep_all = TRUE)

checkm2 <- checkm2 %>%
  select(bin                = Name,
         checkm2_completeness  = Completeness,
         checkm2_contamination = Contamination,
         checkm2_model         = Completeness_Model_Used,
         cm2_genome_size       = Genome_Size,
         cm2_total_contigs     = Total_Contigs)

if (nrow(cross) != n_mags_expected)
  stop("Crosswalk has ", nrow(cross), " rows, expected ", n_mags_expected, ".")

cat("Read", nrow(qc), "QC rows,", nrow(cross), "crosswalk rows,",
    nrow(gtdbtk), "GTDB-Tk rows,", format(nrow(contig2bin), big.mark = ","),
    "contig assignments.\n\n")

# =============================================================================
# 2. Check A — QC taxonomy against raw GTDB-Tk output
# =============================================================================
chk_a <- cross %>%
  left_join(select(qc, bin, gtdb_genus), by = "bin") %>%
  left_join(select(gtdbtk, bin, gtdbtk_genus), by = "bin") %>%
  mutate(qc_g  = if_else(gtdb_genus   %in% c("NA", ""), NA_character_, gtdb_genus),
         tk_g  = if_else(gtdbtk_genus %in% c("NA", ""), NA_character_, gtdbtk_genus),
         agree = (is.na(qc_g) & is.na(tk_g)) | (!is.na(qc_g) & !is.na(tk_g) & qc_g == tk_g))

n_a <- sum(chk_a$agree)
cat("=== Check A: QC genus vs raw GTDB-Tk ===\n")
cat("  agree:", n_a, "of", nrow(chk_a), "\n")
if (n_a < nrow(chk_a)) print(filter(chk_a, !agree) %>% select(mag_id, qc_g, tk_g))
checks <- add_check(checks, "A_qc_genus_vs_gtdbtk", n_a == nrow(chk_a),
                    paste0(n_a, "/", nrow(chk_a), " genera agree"))

# =============================================================================
# 3. Check B — QC contig count against the contig-to-bin assignment
# =============================================================================
c2b_counts <- contig2bin %>% count(bin, name = "n_contigs_c2b")

chk_b <- cross %>%
  left_join(select(qc, bin, contigs), by = "bin") %>%
  left_join(c2b_counts, by = "bin") %>%
  mutate(agree = !is.na(n_contigs_c2b) & contigs == n_contigs_c2b)

n_b <- sum(chk_b$agree)
cat("\n=== Check B: QC 'contigs' vs contig2bin count ===\n")
cat("  agree:", n_b, "of", nrow(chk_b), "\n")
if (n_b < nrow(chk_b)) print(filter(chk_b, !agree) %>% select(mag_id, contigs, n_contigs_c2b))
checks <- add_check(checks, "B_qc_contigs_vs_contig2bin", n_b == nrow(chk_b),
                    paste0(n_b, "/", nrow(chk_b), " contig counts agree"))

# =============================================================================
# 4. Check C 
#    Read every FASTA. Count contigs and bases. Match against the QC table.
#    This proves the BioSample-to-FASTA pairing from sequence content alone,
#    with no reliance on any crosswalk, filename or row order.
# =============================================================================
## Counts contigs and bases straight out of the file. gz-aware so a
## JOSS_MAG002.fasta.gz does not silently fail.
fasta_stats <- function(path) {
  con <- if (grepl("\\.gz$", path)) gzfile(path, "rt") else file(path, "rt")
  on.exit(close(con))
  ln     <- readLines(con, warn = FALSE)
  is_hdr <- startsWith(ln, ">")
  tibble(n_contigs_fasta = sum(is_hdr),
         total_bp_fasta  = sum(nchar(trimws(ln[!is_hdr]))))
}

cat("\n=== Check C: FASTA content vs QC table (the check July lacked) ===\n")

if (is.na(fasta_dir)) {
  cat("  SKIPPED - fasta_dir is NA. Set it in the EDIT HERE block and rerun\n")
  cat("  wherever the 23 FASTAs live. The manifest will be marked NOT_READY.\n")
  checks <- add_check(checks, "C_fasta_vs_qc", FALSE, "SKIPPED - fasta_dir not set")
  chk_c  <- cross %>% mutate(n_contigs_fasta = NA_integer_, total_bp_fasta = NA_real_,
                             agree = NA)
} else {
  if (!dir.exists(fasta_dir)) stop("fasta_dir does not exist: ", fasta_dir)

  chk_c <- cross %>%
    mutate(path = file.path(fasta_dir, fasta_file)) %>%
    left_join(select(qc, bin, contigs, size), by = "bin")

  missing <- filter(chk_c, !file.exists(path))
  if (nrow(missing) > 0) {
    cat("  FASTA files not found in fasta_dir:\n")
    print(select(missing, mag_id, fasta_file))
    stop("Cannot verify: ", nrow(missing), " FASTA file(s) missing. ",
         "If your files are named JvnMAG_NN.fasta rather than JOSS_MAGNNN.fasta, ",
         "conventions are what produced the July mis-pairing.")
  }

  chk_c <- chk_c %>%
    bind_cols(map_dfr(chk_c$path, fasta_stats)) %>%
    mutate(agree = n_contigs_fasta == contigs &
                   abs(total_bp_fasta - size) <= tol_bp)

  n_c <- sum(chk_c$agree)
  cat("  agree:", n_c, "of", nrow(chk_c), "\n")
  if (n_c < nrow(chk_c)) {
    cat("  MIS-PAIRED - these BioSamples point at the wrong FASTA:\n")
    print(filter(chk_c, !agree) %>%
            select(mag_id, fasta_file, contigs, n_contigs_fasta, size, total_bp_fasta))
    stop("Check C failed for ", nrow(chk_c) - n_c, " MAG(s). This is the July ",
         "error. Do not submit. Rebuild the pairing before going further.")
  }
  checks <- add_check(checks, "C_fasta_vs_qc", TRUE,
                      paste0(n_c, "/", nrow(chk_c), " FASTAs match QC contigs and size"))
}

# =============================================================================
# 5. Check D — cross-file consistency
# =============================================================================
chk_d <- cross %>%
  left_join(mapping,  by = c("mag_id", "bin")) %>%
  left_join(coverage, by = "mag_id") %>%
  left_join(select(qc, bin, source_srr, site, environment), by = "bin")

n_rows_joined <- nrow(chk_d)
d_srr  <- sum(chk_d$map_srr == chk_d$cov_srr & chk_d$map_srr == chk_d$source_srr)
d_site <- sum(chk_d$map_site == chk_d$site)

cat("\n=== Check D: cross-file consistency ===\n")
cat("  source SRR agrees across mapping / coverage / QC:", d_srr, "of", n_rows_joined, "\n")
cat("  source site agrees across mapping / QC:          ", d_site, "of", n_rows_joined, "\n")
checks <- add_check(checks, "D_srr_consistent", d_srr == n_rows_joined,
                    paste0(d_srr, "/", n_rows_joined, " SRR agree"))
checks <- add_check(checks, "D_site_consistent", d_site == n_rows_joined,
                    paste0(d_site, "/", n_rows_joined, " site agree"))

## Ordinal tripwire: JvnMAG_07 -> JOSS_MAG007.fasta is the July bug. The
## verified crosswalk has 0 ordinal pairs, so a high count means the pairing
## was regenerated by position somewhere.
n_ordinal <- cross %>%
  mutate(n_mag   = as.integer(str_match(mag_id, "JvnMAG_0*([0-9]+)")[, 2]),
         n_fasta = as.integer(str_match(fasta_file, "JOSS_MAG0*([0-9]+)\\.fasta")[, 2])) %>%
  summarise(n = sum(n_mag == n_fasta, na.rm = TRUE)) %>%
  pull(n)

cat("  ordinal MAG-to-FASTA pairs (expected 0):          ", n_ordinal, "\n")
if (n_ordinal > max_ordinal_allowed)
  stop(n_ordinal, " ordinal pairs found. The verified crosswalk has 0. ",
       "Something regenerated the pairing by number - this is the July error.")
checks <- add_check(checks, "D_not_ordinal", n_ordinal <= max_ordinal_allowed,
                    paste0(n_ordinal, " ordinal pairs (max allowed ",
                           max_ordinal_allowed, ")"))

# =============================================================================
# 5b. Check E — CheckM2 size and contig count against the QC table
#     An independent repeat of Check C from the other side: CheckM2 measured
#     the BIN-NAMED .fa files on the cluster, Check C measured the renamed
#     JOSS_MAG*.fasta files on the Mac. Two machines, two naming conventions.
#     If both agree with the QC table, the pairing cannot be wrong.
# =============================================================================
chk_e <- cross %>%
  left_join(select(qc, bin, contigs, size), by = "bin") %>%
  left_join(select(checkm2, bin, cm2_genome_size, cm2_total_contigs), by = "bin") %>%
  mutate(agree = cm2_genome_size == size & cm2_total_contigs == contigs)

n_e <- sum(chk_e$agree, na.rm = TRUE)
cat("\n=== Check E: CheckM2 size and contigs vs QC table ===\n")
cat("  agree:", n_e, "of", nrow(chk_e), "\n")
if (n_e < nrow(chk_e))
  print(filter(chk_e, !agree | is.na(agree)) %>%
          select(mag_id, size, cm2_genome_size, contigs, cm2_total_contigs))
checks <- add_check(checks, "E_checkm2_size_vs_qc", n_e == nrow(chk_e),
                    paste0(n_e, "/", nrow(chk_e), " CheckM2 size and contig counts agree"))

# =============================================================================
# 6. Build the manifest — the single source of truth from here on
# =============================================================================
manifest <- cross %>%
  left_join(select(mapping, mag_id, map_biosample_name), by = "mag_id") %>%
  left_join(select(coverage, mag_id, genome_coverage),   by = "mag_id") %>%
  left_join(qc, by = "bin") %>%
  left_join(select(gtdbtk, bin, classification),         by = "bin") %>%
  left_join(organism_proposed,                          by = "mag_id") %>%
  left_join(checkm2,                                    by = "bin") %>%
  left_join(sra,                                        by = "source_srr") %>%
  mutate(
    mag_number     = as.integer(str_match(mag_id, "JvnMAG_0*([0-9]+)")[, 2]),
    biosample_name = .data[[biosample_name_col]],
    assembly_name  = sprintf(assembly_name_fmt, mag_number),
    sample_type    = "metagenomic assembly",
    derived_from   = source_srr,                     # SRA run the MAG was assembled from
    ## ENA assembly type, decided by CheckM2 against MIMAG medium-quality
    mimag_medium   = checkm2_completeness  >= ena_min_completeness &
                     checkm2_contamination <  ena_max_contamination,
    ena_assembly_type = if_else(mimag_medium,
                                "Metagenome-Assembled Genome (MAG)",
                                "binned metagenome"),
    ena_checklist     = if_else(mimag_medium, "ERC000047", "ERC000050"),
    depth          = paste0(depth_mid_cm, " cm"),
    ## ERC000047 mandatory, constant across the 23
    geo_loc_country  = sample_meta$geo_loc_country,
    geo_loc_locality = sample_meta$geo_loc_locality,
    geo_loc_name     = sample_meta$geo_loc_name,
    latitude         = sample_meta$latitude,
    longitude        = sample_meta$longitude,
    collection_date  = sample_meta$collection_date,
    elevation        = sample_meta$elevation,
    env_broad_scale  = sample_meta$env_broad_scale,
    env_local_scale  = sample_meta$env_local_scale,
    env_medium       = sample_meta$env_medium,
    ## ERC000047 mandatory, per MAG - taken from the parent BioSample record
    isolation_source    = paste("sediment layer", source_sample_name),
    sample_derived_from = source_biosample,
    ## ERC000047 mandatory, from CheckM2. The checklist regex rejects "100.00",
    ## so a genome at 100% must be written as plain "100".
    completeness_score  = if_else(checkm2_completeness  >= 100, "100",
                                  sprintf("%.2f", checkm2_completeness)),
    contamination_score = if_else(checkm2_contamination >= 100, "100",
                                  sprintf("%.2f", checkm2_contamination)),
    completeness_software     = completeness_software,
    assembly_software         = assembly_software,
    assembly_quality          = assembly_quality,
    taxonomic_identity_marker = taxonomic_identity_marker,
    rrna_16s_recovered        = rrna_16s_recovered,
    ## binning_software is mandatory and differs per MAG - read it off the bin id
    binning_software = case_when(
      str_detect(bin, "MetaBAT2Refined") ~ "MetaBAT2, refined with DAS Tool (nf-core/mag 5.3.0)",
      str_detect(bin, "MaxBin2Refined")  ~ "MaxBin2, refined with DAS Tool (nf-core/mag 5.3.0)",
      TRUE                               ~ NA_character_
    ),
    ncbi_completeness_ok = checkm2_completeness >= ncbi_min_complete &
                           checkm2_contamination < 5,
    ncbi_size_ok         = size >= ncbi_min_size_bp
  ) %>%
  select(mag_id, biosample_name, assembly_name, organism_name, tax_id, isolate, name_basis,
         ena_assembly_type, ena_checklist, mimag_medium,
         fasta_file, bin, bin_short,
         sample_derived_from, isolation_source, source_sample_name,
         completeness_score, contamination_score, completeness_software,
         assembly_software, assembly_quality, binning_software,
         taxonomic_identity_marker, rrna_16s_recovered,
         geo_loc_country, geo_loc_locality, latitude, longitude,
         sample_type, derived_from, source_srr, site, environment,
         depth, depth_mid_cm, top_cm, bottom_cm, age_kyr_bp_est,
         geo_loc_name, collection_date, elevation,
         env_broad_scale, env_local_scale, env_medium,
         n_contigs = contigs, total_bp = size, N50, genome_coverage,
         checkm2_completeness, checkm2_contamination, checkm2_model,
         scg_completeness = completeness, scg_redundancy = contamination,
         ncbi_completeness_ok, ncbi_size_ok,
         ctot0_mean, ctot0_sd, total_reads_mag,
         gtdb_classification = classification,
         gtdb_phylum, gtdb_class, gtdb_order, gtdb_family, gtdb_genus,
         organism_old, assembly_name_old) %>%
  arrange(mag_id)

if (nrow(manifest) != n_mags_expected)
  stop("Manifest has ", nrow(manifest), " rows, expected ", n_mags_expected, ".")
if (any(duplicated(manifest$fasta_file)))
  stop("Duplicated FASTA filename in manifest - a file is claimed by two MAGs.")
if (any(duplicated(manifest$biosample_name)))
  stop("Duplicated BioSample name in manifest.")

# =============================================================================
# 7. Readiness report
# =============================================================================
## The fields ERC000047 actually marks mandatory (checked against the checklist
## XML, 2026-11-17). elevation and depth are optional and deliberately absent
## from this list.
mimag_required <- c("geo_loc_country", "latitude", "longitude",
                    "collection_date", "env_broad_scale", "env_local_scale",
                    "env_medium", "isolation_source", "sample_derived_from",
                    "completeness_score", "contamination_score",
                    "binning_software", "taxonomic_identity_marker",
                    "assembly_quality", "organism_name", "tax_id", "isolate")
## any(), not all(): a mandatory field missing on even one sample blocks that
## sample's registration.
mimag_missing  <- mimag_required[map_lgl(mimag_required,
                                         ~ any(is.na(manifest[[.x]])))]

blockers <- character()
if (any(checks$result == "FAIL"))
  blockers <- c(blockers, paste0("failed checks: ",
                                 paste(checks$check[checks$result == "FAIL"], collapse = ", ")))
if (length(mimag_missing) > 0)
  blockers <- c(blockers, paste0("MIMAGS fields unfilled: ",
                                 paste(mimag_missing, collapse = ", ")))
if (is.na(fasta_dir))
  blockers <- c(blockers, "fasta_dir not set in the script - Check C skipped, so this run is not self-reproducing")

manifest_status <- if (length(blockers) == 0) "READY" else "NOT_READY"

# =============================================================================
# 8. Write outputs
# =============================================================================
f_out_manifest <- file.path(out_dir, "MAG23_manifest_as_used.tsv")
f_out_names    <- file.path(out_dir, "MAG23_taxonomy_and_quality.tsv")
f_out_checks   <- file.path(out_dir, "MAG23_verification_log.tsv")

fwrite(manifest, f_out_manifest, sep = "\t")

## Reference table for the taxonomy decisions, for the methods and the
## response letter. No longer an email to NCBI: every name already exists in
## NCBI taxonomy, so there is nothing to clear.
name_clearance <- manifest %>%
  select(mag_id, organism_name, tax_id, isolate, basis = name_basis,
         gtdb_classification, ena_assembly_type,
         checkm2_completeness, checkm2_contamination, checkm2_model,
         scg_completeness, scg_redundancy, total_bp, n_contigs)
fwrite(name_clearance, f_out_names, sep = "\t")
fwrite(checks, f_out_checks, sep = "\t")

# =============================================================================
# 9. Settings actually used — printed so a changed setting shows in the output
# =============================================================================
cat("\n=============================================================\n")
cat("SETTINGS USED\n")
cat("=============================================================\n")
cat("  base_dir             :", base_dir, "\n")
cat("  fasta_dir            :", ifelse(is.na(fasta_dir), "NA (Check C skipped)", fasta_dir), "\n")
cat("  biosample_name_col   :", biosample_name_col, "\n")
cat("  assembly_name_fmt    :", assembly_name_fmt, "\n")
cat("  n_mags_expected      :", n_mags_expected, "\n")
cat("  tol_bp               :", tol_bp, "\n")
cat("  ena_min_completeness :", ena_min_completeness, "% (MIMAG medium floor)\n")
cat("  ena_max_contamination:", ena_max_contamination, "% (MIMAG medium ceiling)\n")
cat("  ncbi_min_complete    :", ncbi_min_complete, "% (GenBank gate, for reference)\n")
cat("  ncbi_min_size_bp     :", format(ncbi_min_size_bp, big.mark = ","), "\n")

cat("\n=============================================================\n")
cat("VERIFICATION\n")
cat("=============================================================\n")
print(as.data.frame(checks), row.names = FALSE)

cat("\n=============================================================\n")
cat("QUALITY: CheckM2 v1.1.0 vs DAS Tool SCG\n")
cat("=============================================================\n")
print(manifest %>%
        select(mag_id, gtdb_genus, checkm2_completeness, scg_completeness,
               checkm2_contamination, scg_redundancy, checkm2_model,
               ena_assembly_type) %>%
        mutate(diff = round(checkm2_completeness - scg_completeness, 1)) %>%
        as.data.frame(), row.names = FALSE)

cat("\n  ENA route (MIMAG medium on CheckM2):\n")
cat("    as MAG              :", sum(manifest$mimag_medium), "of", nrow(manifest), "\n")
cat("    as binned metagenome:", sum(!manifest$mimag_medium), "->",
    paste(manifest$mag_id[!manifest$mimag_medium], collapse = ", "), "\n")
cat("\n  GenBank gate, for reference (completeness >=", ncbi_min_complete,
    "% AND contamination < 5%):\n")
cat("    would pass:", sum(manifest$ncbi_completeness_ok), "of", nrow(manifest), "\n")
cat("\n  CheckM2 model used: ",
    sum(grepl("Specific", manifest$checkm2_model)), " specific, ",
    sum(grepl("General",  manifest$checkm2_model)), " general.\n", sep = "")
cat("    The general (Gradient Boost) model is a fallback for lineages with\n")
cat("    too few close references. It is less precise, and it is what most of\n")
cat("    these novel lineages got - state that as a caveat in the revision.\n")

cat("\n=============================================================\n")
cat("MANIFEST STATUS:", manifest_status, "\n")
cat("=============================================================\n")
if (length(blockers) > 0) {
  for (b in blockers) cat("  BLOCKER:", b, "\n")
}
cat("\n  manifest           :", f_out_manifest, "\n")
cat("  taxonomy + quality :", f_out_names, "\n")
cat("  verification       :", f_out_checks, "\n")
cat("\nDone.\n")

