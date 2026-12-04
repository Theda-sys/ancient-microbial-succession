# =============================================================================
# 05_fill_ena_checklists fill the ENA sample spreadsheets from the manifest
# Jossavannet ancient 23 MAGs  (ISMECOMMUN-D-26-00666, revision)
#
# PURPOSE
#   Take the checklist template downloaded from Webin, read ITS OWN column
#   names, and fill them from MAG23_manifest_as_used.tsv. Nothing about the
#   template layout is assumed or hardcoded.
#
# REQUIRES
#   MAG23_manifest_as_used.tsv            from 01_build_manifest.R, status READY
#   Checklist_GSC-MIMAGS_ERC000047_*.tsv  downloaded from Webin  (22 MAGs)
#   Checklist_ENA-binned-metagenome_ERC000050_*.tsv              (JvnMAG_07)
#
# OUTPUT
#   ENA_samples_ERC000047_filled.tsv      upload to Webin
#   ENA_samples_ERC000050_filled.tsv      upload to Webin
#   ENA_checklist_fill_report.tsv         what was filled, what was not
#
# =============================================================================

suppressPackageStartupMessages({
  library(data.table); library(dplyr); library(tidyr)
  library(stringr); library(tibble); library(purrr)
})

# =============================================================================
# EDIT HERE — paths and the constants that are the same for every sample
# =============================================================================

work_dir <- "ncbi_resubmission"
f_manifest <- file.path(work_dir, "MAG23_manifest_as_used.tsv")

## The templates as downloaded from Webin. Put them in work_dir. The filename
## carries a timestamp, so these are matched by pattern rather than typed out.
tpl_pattern_mag    <- "^Checklist_GSC-MIMAGS_ERC000047.*\\.tsv$"
tpl_pattern_binned <- "^Checklist_.*ERC000050.*\\.tsv$"

## Study registered 2026-11-17
ena_study  <- "PRJEB130322"
project_nm <- "Ancient metagenome-assembled genomes from a post-glacial marine-freshwater transition, Jossavannet, northern Norway"

## Constants that MIMAGS asks for and that are not per-MAG.
## sequencing_method is the platform the SOURCE reads were generated on
## (NovaSeq 6000, from the SraRunInfo Model column), not the assembler.
const <- list(
  project_name          = project_nm,
  investigation_type    = "metagenome-assembled genome",
  sequencing_method     = "Illumina NovaSeq 6000",
  metagenomic_source    = "sediment metagenome",
  binning_parameters    = "default parameters of nf-core/mag 5.3.0; bins refined with DAS Tool",
  reassembly_post_binning = "No",
  trnas_extracted       = NA_character_,   # not counted; optional on ERC000047
  rrna_23s_recovered    = NA_character_,
  rrna_5s_recovered     = NA_character_,
  host_scientific_name  = NA_character_
)

## Which MAG goes on which checklist. Decided by CheckM2 against MIMAG
## medium quality in 01_build_manifest.R; recomputed here only to confirm.
mag_on_binned_checklist <- "JvnMAG_07"

# =============================================================================
# 0. Preconditions
# =============================================================================
if (!dir.exists(work_dir)) stop("work_dir does not exist: ", work_dir)
if (!file.exists(f_manifest)) stop("Manifest not found: ", f_manifest)

find_template <- function(pattern, label) {
  hits <- list.files(work_dir, pattern = pattern, full.names = TRUE)
  if (length(hits) == 0)
    stop("No ", label, " template found in ", work_dir, "\n",
         "  Download it from Webin (Submit -> Register samples -> Download ",
         "spreadsheet template) and put it here.\n",
         "  Expected a filename matching: ", pattern)
  if (length(hits) > 1) {
    hits <- hits[order(file.mtime(hits), decreasing = TRUE)]
    cat("NOTE: several", label, "templates found; using the newest:\n  ",
        basename(hits[1]), "\n")
  }
  hits[1]
}

manifest <- fread(f_manifest, sep = "\t", data.table = FALSE)
if (nrow(manifest) != 23)
  stop("Manifest has ", nrow(manifest), " rows, expected 23.")
if (!mag_on_binned_checklist %in% manifest$mag_id)
  stop(mag_on_binned_checklist, " is not in the manifest.")

## Confirm the split still matches what the manifest says
split_from_manifest <- manifest$mag_id[manifest$ena_assembly_type == "binned metagenome"]
if (!identical(sort(split_from_manifest), sort(mag_on_binned_checklist)))
  stop("Checklist split disagrees with the manifest.\n",
       "  manifest says binned metagenome: ",
       paste(split_from_manifest, collapse = ", "), "\n",
       "  this script expects: ", paste(mag_on_binned_checklist, collapse = ", "))

cat("Manifest read:", nrow(manifest), "MAGs.\n")
cat("  on ERC000047 (MAG)             :", sum(manifest$ena_assembly_type != "binned metagenome"), "\n")
cat("  on ERC000050 (binned metagenome):", length(mag_on_binned_checklist), "\n\n")

# =============================================================================
# 1. Build the value table — one row per MAG, columns named as ENA names them
#    Keys are normalised template column names (see norm_name below).
# =============================================================================
norm_name <- function(x) {
  x %>%
    str_to_lower() %>%
    str_replace_all("[^a-z0-9]+", " ") %>%
    str_squish()
}

## Per-MAG values. The left-hand side is the ENA field name as written in the
## checklist; it is normalised before matching, so punctuation does not matter.
values_for <- function(m) {
  v <- list(
    "sample_alias"                               = m$mag_id,
    "tax_id"                                     = as.character(m$tax_id),
    "scientific_name"                            = m$organism_name,
    "sample_title"                               = paste(m$organism_name, m$isolate),
    "sample_description"                         = paste0(
      "Damage-authenticated ancient metagenome-assembled genome ", m$isolate,
      " from sedimentary ancient DNA, Jossavannet core ", m$site,
      ", ", m$environment, " horizon, ", m$depth, " depth."),
    "project name"                               = const$project_name,
    "isolate"                                    = m$isolate,
    "sample derived from"                        = m$sample_derived_from,
    "isolation_source"                           = m$isolation_source,
    "isolation source"                           = m$isolation_source,
    "collection date"                            = m$collection_date,
    "geographic location (country and/or sea)"   = m$geo_loc_country,
    "geographic location (region and locality)"  = m$geo_loc_locality,
    "geographic location (latitude)"             = as.character(m$latitude),
    "geographic location (longitude)"            = as.character(m$longitude),
    "geographic location (depth)"                = as.character(m$depth_mid_cm),
    "depth"                                      = as.character(m$depth_mid_cm),
    "broad-scale environmental context"          = m$env_broad_scale,
    "local environmental context"                = m$env_local_scale,
    "environmental medium"                       = m$env_medium,
    "completeness score"                         = m$completeness_score,
    "contamination score"                        = m$contamination_score,
    "completeness software"                      = m$completeness_software,
    "binning software"                           = m$binning_software,
    "assembly software"                          = m$assembly_software,
    "assembly quality"                           = m$assembly_quality,
    "taxonomic identity marker"                  = m$taxonomic_identity_marker,
    "binning parameters"                         = const$binning_parameters,
    "metagenomic source"                         = const$metagenomic_source,
    "investigation type"                         = const$investigation_type,
    "sequencing method"                          = const$sequencing_method,
    "reassembly post binning"                    = const$reassembly_post_binning,
    "16S recovered"                              = m$rrna_16s_recovered,
    "23S recovered"                              = const$rrna_23s_recovered,
    "5S recovered"                               = const$rrna_5s_recovered,
    "number of standard tRNAs extracted"         = const$trnas_extracted,
    "number of replicons"                        = as.character(m$n_contigs),
    "sample collection device or method"          = "sediment core",
    "broker name"                                = NA_character_
  )
  setNames(v, norm_name(names(v)))
}

# =============================================================================
# 2. Fill one template — the template decides the columns, never this script
# =============================================================================
fill_template <- function(tpl_path, mags, out_path, label) {
  lines <- readLines(tpl_path, warn = FALSE)

  ## The header row is the one naming the fields. Find it by a column every
  ## ENA sample checklist carries. Do not assume a line number.
  hdr_candidates <- which(str_detect(lines, regex("sample_alias|tax_id",
                                                  ignore_case = TRUE)))
  if (length(hdr_candidates) == 0)
    stop("Could not find a header row in ", basename(tpl_path),
         " (no line contains sample_alias or tax_id).")
  hdr_idx <- hdr_candidates[1]

  header   <- str_split(lines[hdr_idx], "\t")[[1]]
  header   <- str_replace(header, "^#", "")          # some templates prefix it
  preamble <- if (hdr_idx > 1) lines[seq_len(hdr_idx - 1)] else character(0)

  ## Any '#' lines immediately after the header (units, format hints) are kept
  tail_meta <- character(0)
  j <- hdr_idx + 1
  while (j <= length(lines) && str_starts(str_trim(lines[j]), "#")) {
    tail_meta <- c(tail_meta, lines[j]); j <- j + 1
  }

  cat("\n=== ", label, " ===\n", sep = "")
  cat("  template   :", basename(tpl_path), "\n")
  cat("  header line:", hdr_idx, "with", length(header), "columns\n")
  cat("  preamble   :", length(preamble), "line(s) preserved\n")
  cat("  unit rows  :", length(tail_meta), "line(s) preserved\n")

  hdr_norm <- norm_name(header)

  ## Build the data block, column by column, in the template's own order
  rows <- map(seq_len(nrow(mags)), function(i) {
    v <- values_for(mags[i, ])
    out <- map_chr(hdr_norm, function(h) {
      if (h %in% names(v)) {
        val <- v[[h]]
        if (length(val) != 1 || is.na(val)) "" else as.character(val)
      } else ""
    })
    paste(out, collapse = "\t")
  })

  ## Report: template columns nothing filled, and mapping keys never used
  v1        <- values_for(mags[1, ])
  unfilled  <- header[!hdr_norm %in% names(v1)]
  filled_na <- header[hdr_norm %in% names(v1) &
                      map_lgl(hdr_norm, ~ .x %in% names(v1) &&
                                (length(v1[[.x]]) != 1 || is.na(v1[[.x]])))]
  unused    <- setdiff(names(v1), hdr_norm)

  cat("  filled     :", sum(hdr_norm %in% names(v1)) - length(filled_na),
      "of", length(header), "columns\n")
  if (length(filled_na) > 0) {
    cat("  EMPTY because the value is unknown (left blank, not guessed):\n")
    for (x in filled_na) cat("     -", x, "\n")
  }
  if (length(unfilled) > 0) {
    cat("  NOT MAPPED - this script has no value for these template columns:\n")
    for (x in unfilled) cat("     -", x, "\n")
    cat("     Check whether any are MANDATORY in Webin before uploading.\n")
  }
  if (length(unused) > 0) {
    cat("  mapping keys with no matching template column (harmless, but a\n")
    cat("  sign a field name may be spelled differently here):\n")
    for (x in unused) cat("     -", x, "\n")
  }

  writeLines(c(preamble, paste(header, collapse = "\t"), tail_meta,
               unlist(rows)), out_path)
  cat("  written    :", out_path, "\n")

  tibble(checklist = label,
         column    = header,
         status    = case_when(
           header %in% filled_na ~ "empty - value unknown",
           header %in% unfilled  ~ "NOT MAPPED - check if mandatory",
           TRUE                  ~ "filled"))
}

# =============================================================================
# 3. Run both checklists
# =============================================================================
mags_mag    <- manifest %>% filter(mag_id != mag_on_binned_checklist)
mags_binned <- manifest %>% filter(mag_id == mag_on_binned_checklist)

rep1 <- fill_template(find_template(tpl_pattern_mag, "ERC000047 MIMAGS"),
                      mags_mag,
                      file.path(work_dir, "ENA_samples_ERC000047_filled.tsv"),
                      "ERC000047 GSC MIMAGS (22 MAGs)")

rep2 <- NULL
binned_tpl <- tryCatch(find_template(tpl_pattern_binned, "ERC000050 binned metagenome"),
                       error = function(e) { cat("\n", conditionMessage(e), "\n"); NULL })
if (!is.null(binned_tpl)) {
  rep2 <- fill_template(binned_tpl, mags_binned,
                        file.path(work_dir, "ENA_samples_ERC000050_filled.tsv"),
                        "ERC000050 binned metagenome (JvnMAG_07)")
} else {
  cat("\nERC000050 skipped - download that template too, then rerun.\n")
}

report <- bind_rows(rep1, rep2)
f_report <- file.path(work_dir, "ENA_checklist_fill_report.tsv")
fwrite(report, f_report, sep = "\t")

# =============================================================================
# 4. Settings used
# =============================================================================
cat("\n=============================================================\n")
cat("SETTINGS USED\n")
cat("=============================================================\n")
cat("  manifest          :", f_manifest, "\n")
cat("  ena_study         :", ena_study, "\n")
cat("  binned checklist  :", mag_on_binned_checklist, "\n")
cat("  sequencing_method :", const$sequencing_method, "\n")
cat("  investigation_type:", const$investigation_type, "\n")
