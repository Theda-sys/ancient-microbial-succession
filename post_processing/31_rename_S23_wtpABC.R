# =============================================================================
# 31_rename_S23_wtpABC.R
#
# PURPOSE
#   Rename the transporter subunits in Supplementary Table S23 from the Mod
#   letters to the manuscript's wtp names, across every sheet at once.
#
# WHAT WAS WRONG
#       sheet says                        manuscript says
#       ModB (K15497, ATP-binding)        wtpC (K15497, ATP-binding)
#       ModC (K15496, permease)           wtpB (K15496, permease)
#       ModA (K15495, substrate-binding)  wtpA (K15495, substrate-binding)
#   The sheet's ModB IS the text's wtpC, and the sheet's ModC IS the text's
#   wtpB. The Mod letters are also wrong as Mod nomenclature, where ModB is
#   the permease and ModC the ATPase.
#
#   1. S23F's counts follow the KO, and match the manuscript per KO:
#        K15497  5/5 ancient, 13/31 modern, p 0.0455  = text's wtpC
#        K15496  4/5 ancient,  0/31 modern, p 8.49e-5 = text's wtpB
#        K15495  5/5 ancient,  4/31 modern, p 3.34e-4 = text's wtpA
#      Section 2 below re-asserts all nine numbers before anything is written.
#   2. S23E row 2 (the J3 MAG) lists recovered "ModB;ModA" and missing
#      "ModC" = K15496 = the permease. The manuscript says of that MAG
#      "the J3 lineage lacks a recoverable permease subunit". Agrees.
#   3. fig6.svg pairs all 13 gene labels with their KO 9 units away: every
#      ModB beside (K15497), every ModC beside (K15496). 13 of 13 consistent.
#
# REQUIRES  openxlsx, and the zip/unzip binaries that ship with macOS.
# =============================================================================

suppressPackageStartupMessages({
  library(openxlsx); library(tools)
})

DRY_RUN            <- FALSE   
SORT_SUBUNIT_LISTS <- TRUE   


rev_dir  <- file.path("revision_analyses")
bak_dir  <- file.path(rev_dir, "backups_S23")

TARGET   <- file.path("Supplementary_Tabels_1/Supplementary_Table_S23.xlsx")
OTHERS   <- c(file.path(rev_dir, "revision_docs/Supplementary_Tabels/Supplementary_Table_S23.xlsx"),
              file.path(rev_dir, "submission_supplements/Supplementary_Table_S23.xlsx"))

SS_PATH  <- "xl/sharedStrings.xml"

hdr <- function(x) cat("\n==============================================================\n  ",
                       x, "\n==============================================================\n")
ok  <- function(...) cat("  [OK]    ", ..., "\n")
bad <- function(...) cat("  [CHECK] ", ..., "\n")

if (!file.exists(TARGET)) stop("MISSING TARGET: ", TARGET)

## -----------------------------------------------------------------------------
## The 15 strings, written out one by one. Nothing is pattern-matched, so a
## string this script has never seen cannot be silently rewritten - section 3
## stops if the workbook contains a Mod string that is not in this list.
## -----------------------------------------------------------------------------
RENAME <- c(
  "ModB"                                     = "wtpC",
  "ModC"                                     = "wtpB",
  "ModA"                                     = "wtpA",
  "ModB (ATP-binding)"                       = "wtpC (ATP-binding)",
  "ModC (permease)"                          = "wtpB (permease)",
  "ModB (K15497, ATP-binding)"               = "wtpC (K15497, ATP-binding)",
  "ModC (K15496, permease)"                  = "wtpB (K15496, permease)",
  "ModA (K15495, substrate-binding)"         = "wtpA (K15495, substrate-binding)",
  ## the " / WtpA" was already a half-correction; collapse it to one name
  "ModA / WtpA (substrate-binding)"          = "wtpA (K15495, substrate-binding)",
  "Synteny around J3 ModA"                   = "Synteny around J3 wtpA",
  "operon-adjacent; not independent of ModABC" =
    "operon-adjacent; not independent of wtpABC",
  "Full ModABC transporter (ModA+ModB+ModC)" =
    "Full WtpABC transporter (wtpA+wtpB+wtpC)",
  "Supplementary Table S23. Ancient-enriched orthogroups and the ModABC transporter region" =
    "Supplementary Table S23. Ancient-enriched orthogroups and the WtpABC transporter region"
)
## the two subunit SETS in S23E, handled separately so SORT_SUBUNIT_LISTS applies
SETS <- if (SORT_SUBUNIT_LISTS) {
  c("ModB;ModA" = "wtpA;wtpC", "ModB;ModA;ModC" = "wtpA;wtpB;wtpC")
} else {
  c("ModB;ModA" = "wtpC;wtpA", "ModB;ModA;ModC" = "wtpC;wtpA;wtpB")
}
RENAME <- c(RENAME, SETS)

# =============================================================================
# 1. UNPACK A WORKING COPY
# =============================================================================
hdr("1. UNPACK")

work <- file.path(tempdir(), "S23_work")
unlink(work, recursive = TRUE); dir.create(work, recursive = TRUE)
unzip(TARGET, exdir = work)

members_before <- list.files(work, recursive = TRUE, all.files = TRUE, no.. = TRUE)
ssf <- file.path(work, SS_PATH)
if (!file.exists(ssf)) stop("no ", SS_PATH, " in the workbook - cannot proceed")
ok(sprintf("%d archive members | md5 %s", length(members_before),
           substr(md5sum(TARGET), 1, 12)))

read_text <- function(p) {
  n <- file.info(p)$size
  con <- file(p, "rb"); on.exit(close(con))
  s <- rawToChar(readBin(con, "raw", n)); Encoding(s) <- "UTF-8"; s
}
ss <- read_text(ssf)

# =============================================================================
# 2. PROVE THE NUMBERS FOLLOW THE KO, BEFORE CHANGING ANY LABEL
# =============================================================================
hdr("2. PRE-FLIGHT: do S23F's counts match the manuscript, per KO?")

s23f <- read.xlsx(TARGET, sheet = "S23F_fisher_stats")
need <- c("feature", "ancient", "modern_HQ", "p")
if (!all(need %in% names(s23f)))
  stop("S23F is not the expected layout; columns are: ", paste(names(s23f), collapse = ", "))

## KO -> what the manuscript says about it, and the Mod letter it ships under
EXPECT <- list(
  K15497 = list(mod = "ModB", wtp = "wtpC", anc = "5/5", mod_hq = "13/31", p = 0.0454545454545455),
  K15496 = list(mod = "ModC", wtp = "wtpB", anc = "4/5", mod_hq = "0/31",  p = 8.48824378236143e-05),
  K15495 = list(mod = "ModA", wtp = "wtpA", anc = "5/5", mod_hq = "4/31",  p = 3.34224598930481e-04)
)
for (ko in names(EXPECT)) {
  e  <- EXPECT[[ko]]
  ix <- grep(ko, s23f$feature, fixed = TRUE)
  if (length(ix) != 1L)
    stop("expected exactly one S23F row mentioning ", ko, ", found ", length(ix))
  row <- s23f[ix, ]
  if (!startsWith(as.character(row$feature), e$mod))
    stop(ko, " is labelled '", row$feature, "', not the expected '", e$mod,
         "' - the workbook is not in the state this script was written for")
  if (as.character(row$ancient)   != e$anc)
    stop(ko, ": ancient is ",   row$ancient,   ", expected ", e$anc)
  if (as.character(row$modern_HQ) != e$mod_hq)
    stop(ko, ": modern_HQ is ", row$modern_HQ, ", expected ", e$mod_hq)
  if (abs(as.numeric(row$p) - e$p) > 1e-12)
    stop(ko, ": p is ", row$p, ", expected ", e$p)
  ok(sprintf("%s  %-5s -> %-5s  ancient %-5s modern %-6s p %.4g",
             ko, e$mod, e$wtp, e$anc, e$mod_hq, e$p))
}
cat("  => every count and p follows the KO, so this is a RELABEL ONLY.\n")

if (any(grepl("#NUM!", as.character(s23f$odds_ratio), fixed = TRUE)))
  bad(sum(grepl("#NUM!", as.character(s23f$odds_ratio), fixed = TRUE)),
      "of", nrow(s23f), "odds_ratio cells are '#NUM!' - see the report at the end")

# =============================================================================
# 3. NO UNKNOWN Mod STRING MAY EXIST
# =============================================================================
hdr("3. PRE-FLIGHT: is every Mod string one this script knows?")

si     <- regmatches(ss, gregexpr("<si>.*?</si>", ss))[[1]]
txt    <- gsub("<[^>]+>", "", si)
txt    <- gsub("&amp;", "&", gsub("&lt;", "<", gsub("&gt;", ">", txt)))
mod_ix <- grep("Mod", txt)
unknown <- setdiff(txt[mod_ix], names(RENAME))
cat(sprintf("  %d shared strings, %d of them contain 'Mod'\n", length(txt), length(mod_ix)))
if (length(unknown))
  stop("these Mod strings are not in the RENAME list - add them deliberately:\n    ",
       paste(unknown, collapse = "\n    "))
ok("all ", length(mod_ix), " Mod strings are covered by the RENAME list")
for (s in txt[mod_ix])
  cat(sprintf("      %-44s -> %s\n", substr(s, 1, 44), RENAME[[s]]))

# =============================================================================
# 4. SUBSTITUTE, LONGEST FIRST
#
#   Longest-first matters: "ModB (K15497, ATP-binding)" must be replaced as a
#   whole before the bare "ModB" rule can bite into it.
# =============================================================================
hdr("4. SUBSTITUTE")

ord    <- order(nchar(names(RENAME)), decreasing = TRUE)
ss_new <- ss
n_hits <- integer(0)
for (i in ord) {
  from <- names(RENAME)[i]; to <- RENAME[[i]]
  ## only inside text nodes, which is where every <si> body lives
  pat <- paste0(">", from, "<")
  rep <- paste0(">", to, "<")
  m   <- gregexpr(pat, ss_new, fixed = TRUE)[[1]]
  k   <- if (m[1] == -1L) 0L else length(m)
  if (k > 0L) ss_new <- gsub(pat, rep, ss_new, fixed = TRUE)
  n_hits[from] <- k
}
for (nm in names(n_hits)[n_hits > 0])
  cat(sprintf("      %2d x  %s\n", n_hits[[nm]], nm))
if (sum(n_hits) != length(mod_ix))
  stop("substituted ", sum(n_hits), " strings but ", length(mod_ix),
       " contained 'Mod' - refusing to write")
ok(sum(n_hits), " strings rewritten")

chk <- gsub("<[^>]+>", "", regmatches(ss_new, gregexpr("<si>.*?</si>", ss_new))[[1]])
if (any(grepl("Mod", chk))) stop("'Mod' still present after substitution: ",
                                 paste(grep("Mod", chk, value = TRUE), collapse = " | "))
ok("no 'Mod' remains in the rewritten strings")

if (DRY_RUN) {
  hdr("DRY RUN - nothing written")
  cat("  Set DRY_RUN <- FALSE to apply this to\n    ", TARGET, "\n", sep = "")
} else {

# =============================================================================
# 5. BACK UP, THEN WRITE
# =============================================================================
hdr("5. WRITE")

if (!dir.exists(bak_dir)) dir.create(bak_dir, recursive = TRUE)
stamp <- format(Sys.time(), "%Y%m%d_%H%M%S")
## unique by construction: the full path relative to base_dir, separators
## flattened. basename() alone is NOT unique here - three copies of S23 share
## the filename, and two of their parent folders are both "Supplementary_Tabels".
rel <- sub(paste0("^", base_dir, "/?"), "", TARGET)
bak <- file.path(bak_dir, sprintf("S23_restore_%s_%s", stamp, gsub("/", "__", rel)))
if (!file.copy(TARGET, bak, overwrite = FALSE))
  stop("BACKUP FAILED for ", TARGET, " - nothing written")
ok("backup -> ", bak)

con <- file(ssf, "wb"); writeBin(charToRaw(ss_new), con); close(con)

## on.exit() only works inside a function, so the directory change lives in
## one - otherwise a failing zip would leave the session in the temp folder.
## -nw disables wildcard expansion, so the literal "[Content_Types].xml" is
## taken as a filename rather than a character class.
rezip <- function(dir, files, out) {
  owd <- setwd(dir); on.exit(setwd(owd), add = TRUE)
  unlink(out)
  zip(out, files = files, flags = "-X9qnw")
}
tmp_out <- file.path(tempdir(), "S23_rebuilt.xlsx")
zrc <- rezip(work, members_before, tmp_out)
if (zrc != 0 || !file.exists(tmp_out)) stop("zip failed (code ", zrc, ") - ",
                                            TARGET, " is untouched; backup at ", bak)
file.copy(tmp_out, TARGET, overwrite = TRUE)
ok("rewrote ", TARGET)

# =============================================================================
# 6. PROVE ONLY THE LABELS CHANGED
# =============================================================================
hdr("6. VERIFY")

restore <- function(msg) { file.copy(bak, TARGET, overwrite = TRUE); stop(msg, " - RESTORED from backup") }

a <- file.path(tempdir(), "S23_cmp_old"); b <- file.path(tempdir(), "S23_cmp_new")
unlink(c(a, b), recursive = TRUE); dir.create(a); dir.create(b)
unzip(bak, exdir = a); unzip(TARGET, exdir = b)
ma <- sort(list.files(a, recursive = TRUE, all.files = TRUE, no.. = TRUE))
mb <- sort(list.files(b, recursive = TRUE, all.files = TRUE, no.. = TRUE))
if (!identical(ma, mb)) restore("the archive member list changed")
ok("member list identical (", length(mb), " files)")

changed <- ma[vapply(ma, function(f)
  unname(md5sum(file.path(a, f))) != unname(md5sum(file.path(b, f))), logical(1))]
if (!identical(changed, SS_PATH))
  restore(paste("these members changed, expected only", SS_PATH, ":",
                paste(changed, collapse = ", ")))
ok("every member byte-identical except ", SS_PATH,
   " - no cell, number or format was touched")

after <- read.xlsx(TARGET, sheet = "S23F_fisher_stats")
for (ko in names(EXPECT)) {
  e <- EXPECT[[ko]]; ix <- grep(ko, after$feature, fixed = TRUE)
  if (length(ix) != 1L) restore(paste("lost the", ko, "row"))
  r <- after[ix, ]
  if (!startsWith(as.character(r$feature), e$wtp))
    restore(paste(ko, "is now labelled", r$feature, "not", e$wtp))
  if (as.character(r$ancient) != e$anc || as.character(r$modern_HQ) != e$mod_hq ||
      abs(as.numeric(r$p) - e$p) > 1e-12)
    restore(paste("the numbers on", ko, "moved"))
  ok(sprintf("%s now reads '%s' | ancient %s modern %s p %.4g (unchanged)",
             ko, r$feature, r$ancient, r$modern_HQ, as.numeric(r$p)))
}
}


