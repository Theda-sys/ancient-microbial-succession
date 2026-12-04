# =============================================================================
# 06_build_webin_manifests — gzip the FASTAs and write 23 Webin-CLI manifests
# Jossavannet ancient 23 MAGs  (ISMECOMMUN-D-26-00666, revision)
#
# PURPOSE
#   Produce everything Webin-CLI needs for the 23 assembly submissions, from
#   MAG23_manifest_as_used.tsv and nothing else.
#
#
# REQUIRES
#   MAG23_manifest_as_used.tsv       from 01_build_manifest.R, status READY
#   NCBI_MAG23_fastas/*.fasta        the 23 genomes
#   ENA study PRJEB130322            registered 2026-11-17
#   The 23 samples registered at ENA under aliases JvnMAG_01 .. JvnMAG_23
#     (upload ENA_samples_ERC000047_filled.tsv and
#      ENA_samples_ERC000050_filled.tsv in Webin first - Webin-CLI resolves
#      SAMPLE by alias, so no accessions need copying back)
#
# OUTPUT
#   webin_submission/fasta/*.fasta.gz   compressed copies; originals untouched
#   webin_submission/manifests/*.txt    one manifest per genome
#   webin_submission/run_webin.sh       validate-all then submit-all
#   webin_submission/MANIFEST_INDEX.tsv what was written for which MAG
# =============================================================================

suppressPackageStartupMessages({
  library(data.table); library(dplyr); library(stringr)
  library(tibble); library(purrr)
})

# =============================================================================
# EDIT HERE — paths, accessions and the constants Webin-CLI needs
# =============================================================================

work_dir   <- "ncbi_resubmission"
f_manifest <- file.path(work_dir, "MAG23_manifest_as_used.tsv")
fasta_dir  <- file.path(work_dir, "NCBI_MAG23_fastas")
out_root   <- file.path(work_dir, "webin_submission")

## ENA study, from the receipt of 2026-11-17
ena_study  <- "PRJEB130322"
webin_user <- "Webin-77433"

## Where the webin-cli jar lives
webin_jar  <- "~/webin-cli.jar"

## Assembly name. Must not contain the organism's taxonomic name, must match
## ^[A-Za-z0-9][A-Za-z0-9 _#-.]*$ and be at most 50 characters (ENA rules).
## Underscores rather than spaces, to keep it unambiguous in shell commands.
assemblyname_fmt <- "Jossavannet_MAG_%03d"

## Constants for every manifest
program_name   <- "MEGAHIT v1.2.9"      # the assembler, not the binner
platform_name  <- "ILLUMINA"
moleculetype   <- "genomic DNA"

include_run_ref <- TRUE

## Recompress even if a .fasta.gz is already there
force_gzip <- FALSE

n_expected <- 23
tol_bp     <- 0        # exact match required on total bases

# =============================================================================
# 0. Preconditions
# =============================================================================
if (!file.exists(f_manifest)) stop("Manifest not found: ", f_manifest)
if (!dir.exists(fasta_dir))   stop("FASTA directory not found: ", fasta_dir)

manifest <- fread(f_manifest, sep = "\t", data.table = FALSE)
if (nrow(manifest) != n_expected)
  stop("Manifest has ", nrow(manifest), " rows, expected ", n_expected, ".")

dir_fa  <- file.path(out_root, "fasta")
dir_mf  <- file.path(out_root, "manifests")
for (d in c(out_root, dir_fa, dir_mf))
  if (!dir.exists(d)) dir.create(d, recursive = TRUE)

cat("Writing to:", out_root, "\n")
cat("Study      :", ena_study, "\n")
cat("Account    :", webin_user, "\n\n")

# =============================================================================
# 1. Guard — every FASTA named in the manifest must exist, and only those
# =============================================================================
manifest <- manifest %>% mutate(fasta_path = file.path(fasta_dir, fasta_file))

missing <- manifest %>% filter(!file.exists(fasta_path))
if (nrow(missing) > 0) {
  print(select(missing, mag_id, fasta_file))
  stop(nrow(missing), " FASTA file(s) named in the manifest are not in ", fasta_dir)
}

on_disk <- basename(list.files(fasta_dir, pattern = "\\.fasta$"))
extra   <- setdiff(on_disk, manifest$fasta_file)
if (length(extra) > 0)
  cat("NOTE:", length(extra), "FASTA file(s) in the directory are not in the",
      "manifest and will be ignored:\n   ", paste(extra, collapse = ", "), "\n\n")

# =============================================================================
# 2. The July guard, once more, on the files actually being uploaded
# =============================================================================
fasta_stats <- function(path) {
  con <- if (grepl("\\.gz$", path)) gzfile(path, "rt") else file(path, "rt")
  on.exit(close(con))
  ln     <- readLines(con, warn = FALSE)
  is_hdr <- startsWith(ln, ">")
  tibble(n_contigs_fasta = sum(is_hdr),
         total_bp_fasta  = sum(nchar(trimws(ln[!is_hdr]))))
}

cat("=== Verifying the 23 submission FASTAs against the manifest ===\n")
stats <- map_dfr(manifest$fasta_path, fasta_stats)
manifest <- bind_cols(manifest, stats) %>%
  mutate(fasta_ok = n_contigs_fasta == n_contigs &
                    abs(total_bp_fasta - total_bp) <= tol_bp)

n_ok <- sum(manifest$fasta_ok)
cat("  match:", n_ok, "of", nrow(manifest), "\n")
if (n_ok < nrow(manifest)) {
  print(manifest %>% filter(!fasta_ok) %>%
          select(mag_id, fasta_file, n_contigs, n_contigs_fasta,
                 total_bp, total_bp_fasta) %>% as.data.frame(), row.names = FALSE)
  stop("Submission FASTA verification failed for ", nrow(manifest) - n_ok,
       " genome(s). This is the July error. Do not submit.")
}
cat("  every genome's contig count and total length match. Pairing confirmed.\n\n")

# =============================================================================
# 3. Compress — copies only. The originals are never modified.
# =============================================================================
gzip_copy <- function(src, dest) {
  if (file.exists(dest) && !force_gzip) return("kept")
  ln  <- readLines(src, warn = FALSE)
  con <- gzfile(dest, "wt"); on.exit(close(con))
  writeLines(ln, con)
  "written"
}

cat("=== Compressing (ENA requires GZIP) ===\n")
manifest <- manifest %>%
  mutate(fasta_gz = file.path(dir_fa, paste0(fasta_file, ".gz")))
actions <- map2_chr(manifest$fasta_path, manifest$fasta_gz, gzip_copy)
cat("  written:", sum(actions == "written"), " kept:", sum(actions == "kept"), "\n")

bad_gz <- manifest %>% filter(!file.exists(fasta_gz) | file.size(fasta_gz) == 0)
if (nrow(bad_gz) > 0) stop("Empty or missing .gz for: ",
                           paste(bad_gz$mag_id, collapse = ", "))

## Read the compressed copies back and re-verify. A silent truncation here
## would be invisible until ENA rejected the file.
cat("  verifying the compressed copies...\n")
gz_stats <- map_dfr(manifest$fasta_gz, fasta_stats)
gz_ok <- gz_stats$n_contigs_fasta == manifest$n_contigs &
         abs(gz_stats$total_bp_fasta - manifest$total_bp) <= tol_bp
if (!all(gz_ok))
  stop("Compressed copy does not match the original for: ",
       paste(manifest$mag_id[!gz_ok], collapse = ", "))
cat("  all", nrow(manifest), "compressed copies verified.\n\n")

# =============================================================================
# 4. Write one manifest per genome
# =============================================================================
manifest <- manifest %>%
  mutate(mag_number    = as.integer(str_match(mag_id, "JvnMAG_0*([0-9]+)")[, 2]),
         assembly_name = sprintf(assemblyname_fmt, mag_number),
         manifest_file = file.path(dir_mf, paste0(mag_id, "_manifest.txt")))

## ENA rules on ASSEMBLYNAME, checked rather than assumed
bad_name <- manifest %>%
  filter(nchar(assembly_name) > 50 |
         !str_detect(assembly_name, "^[A-Za-z0-9][A-Za-z0-9 _#.-]*$"))
if (nrow(bad_name) > 0)
  stop("ASSEMBLYNAME breaks ENA's rules for: ",
       paste(bad_name$assembly_name, collapse = ", "))
if (any(duplicated(manifest$assembly_name)))
  stop("Duplicate ASSEMBLYNAME.")

write_one <- function(m) {
  ln <- c(
    paste0("STUDY\t",         ena_study),
    paste0("SAMPLE\t",        m$mag_id),          # alias; Webin-CLI resolves it
    paste0("ASSEMBLYNAME\t",  m$assembly_name),
    paste0("ASSEMBLY_TYPE\t", m$ena_assembly_type),
    paste0("COVERAGE\t",      m$genome_coverage),
    paste0("PROGRAM\t",       program_name),
    paste0("PLATFORM\t",      platform_name),
    paste0("MOLECULETYPE\t",  moleculetype),
    ## ABSOLUTE path. Webin-CLI resolves manifest file paths against
    ## -inputDir, which defaults to the CURRENT WORKING DIRECTORY and not to
    ## the manifest's own location. A relative path here silently resolves
    ## somewhere else depending on where the runner is invoked from.
    paste0("FASTA\t",         normalizePath(m$fasta_gz, mustWork = TRUE))
  )
  if (include_run_ref) ln <- c(ln, paste0("RUN_REF\t", m$derived_from))
  writeLines(ln, m$manifest_file)
  m$manifest_file
}

cat("=== Writing manifests ===\n")
walk(seq_len(nrow(manifest)), ~ write_one(manifest[.x, ]))
cat("  ", nrow(manifest), "manifest files in", dir_mf, "\n\n")

# =============================================================================
# 5. Write the runner
# =============================================================================
runner <- file.path(out_root, "run_webin.sh")
writeLines(c(
  "#!/usr/bin/env bash",
  "# Webin-CLI runner for the Jossavannet 23 MAGs.",
  "# Generated by 06_build_webin_manifests.R - do not edit by hand.",
  "#",
  "# BEFORE RUNNING",
  "#   conda activate webin          # the env holding Java 21",
  "#   read -rs WEBIN_PASSWORD && export WEBIN_PASSWORD",
  "#                                 # -s keeps it out of shell history",
  "#",
  "# THEN",
  "#   bash run_webin.sh validate    # checks all 23 locally, uploads nothing",
  "#   bash run_webin.sh submit      # only after validate is clean",
  "",
  "set -uo pipefail",
  "",
  paste0("WEBIN_JAR=\"", webin_jar, "\""),
  paste0("WEBIN_USER=\"", webin_user, "\""),
  "MODE=\"${1:-validate}\"",
  "HERE=\"$(cd \"$(dirname \"${BASH_SOURCE[0]}\")\" && pwd)\"",
  "",
  "if [[ \"$MODE\" != \"validate\" && \"$MODE\" != \"submit\" ]]; then",
  "  echo \"Usage: bash run_webin.sh [validate|submit]\" >&2; exit 1",
  "fi",
  "if [[ -z \"${WEBIN_PASSWORD:-}\" ]]; then",
  "  echo \"WEBIN_PASSWORD is not set. Run:\" >&2",
  "  echo \"  read -rs WEBIN_PASSWORD && export WEBIN_PASSWORD\" >&2",
  "  exit 1",
  "fi",
  "if [[ ! -f \"${WEBIN_JAR/#\\~/$HOME}\" ]]; then",
  "  echo \"webin-cli jar not found at $WEBIN_JAR\" >&2; exit 1",
  "fi",
  "",
  "# Webin-CLI does not create -outputDir itself; it errors with",
  "# \"Unable to write to the output directory\" if it is missing.",
  "mkdir -p \"$HERE/webin_out\" || { echo \"Cannot create $HERE/webin_out\" >&2; exit 1; }",
  "",
  "fail=0; ok=0",
  "for m in \"$HERE\"/manifests/*_manifest.txt; do",
  "  name=$(basename \"$m\" _manifest.txt)",
  "  echo \"--- $name ($MODE) ---\"",
  "  # -Dlogback... silences ~30 lines of logging-config noise per genome,",
  "  # so that ERROR lines are actually findable in the output.",
  "  if java -Dlogback.statusListenerClass=ch.qos.logback.core.status.NopStatusListener \\",
  "       -jar \"${WEBIN_JAR/#\\~/$HOME}\" \\",
  "       -username \"$WEBIN_USER\" -password \"$WEBIN_PASSWORD\" \\",
  "       -context genome -manifest \"$m\" -\"$MODE\" \\",
  "       -outputDir \"$HERE/webin_out\"; then",
  "    ok=$((ok+1))",
  "  else",
  "    fail=$((fail+1)); echo \"FAILED: $name\" >&2",
  "  fi",
  "done",
  "echo",
  "echo \"$MODE finished: $ok ok, $fail failed.\"",
  "if [[ \"$fail\" -gt 0 ]]; then",
  "  echo \"Reports are under $HERE/webin_out/genome/*/validate/\" >&2",
  "  exit 1",
  "fi"
), runner)
Sys.chmod(runner, "0755")

# =============================================================================
# 6. Index and report
# =============================================================================
index <- manifest %>%
  select(mag_id, assembly_name, ena_assembly_type, organism_name, tax_id,
         fasta_file, fasta_gz = fasta_gz, genome_coverage,
         n_contigs, total_bp, derived_from, manifest_file) %>%
  mutate(fasta_gz = basename(fasta_gz), manifest_file = basename(manifest_file))
f_index <- file.path(out_root, "MANIFEST_INDEX.tsv")
fwrite(index, f_index, sep = "\t")

cat("=============================================================\n")
cat("SETTINGS USED\n")
cat("=============================================================\n")
cat("  ena_study       :", ena_study, "\n")
cat("  webin_user      :", webin_user, "\n")
cat("  webin_jar       :", webin_jar, "\n")
cat("  assemblyname_fmt:", assemblyname_fmt, "\n")
cat("  program         :", program_name, "\n")
cat("  platform        :", platform_name, "\n")
cat("  moleculetype    :", moleculetype, "\n")
cat("  include_run_ref :", include_run_ref, "\n")

cat("\n  as MAG              :", sum(manifest$ena_assembly_type != "binned metagenome"), "\n")
cat("  as binned metagenome:", sum(manifest$ena_assembly_type == "binned metagenome"),
    "->", paste(manifest$mag_id[manifest$ena_assembly_type == "binned metagenome"],
                collapse = ", "), "\n")

cat("\n=============================================================\n")
cat("EXAMPLE MANIFEST (", manifest$mag_id[1], ")\n", sep = "")
cat("=============================================================\n")
cat(readLines(manifest$manifest_file[1]), sep = "\n"); cat("\n")

cat("\n=============================================================\n")
cat("NEXT\n")
cat("=============================================================\n")
cat("  0. Upload the two sample sheets in Webin first, or SAMPLE aliases\n")
cat("     will not resolve.\n")
cat("  1. cd", out_root, "\n")
cat("  2. conda activate webin\n")
cat("  3. read -rs WEBIN_PASSWORD && export WEBIN_PASSWORD\n")
cat("  4. bash run_webin.sh validate      # uploads nothing\n")
cat("  5. bash run_webin.sh submit        # only if validate is clean\n")
cat("\n  index:", f_index, "\n")
cat("\nDone.\n")
