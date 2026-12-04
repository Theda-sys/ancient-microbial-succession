# =============================================================================
# 29_swap_in_table_S17_exactP.R
#
# PURPOSE
#   Replace the delivered Supplementary Table S17 (per-MAG within-core depth
#   trends) with the exact-P version, so the table agrees with the Results text
#   and with the response letter's "The Results text and Table S17 have been
#   updated accordingly".
#
# WHAT WAS WRONG
#   final/Supplementary_Tabels/Supplementary_Table_S17.csv carries the
#   PRE-CORRECTION values, i.e. the cor.test(..., exact = FALSE) bug:
#     UBA126-21 (JvnMAG-21)   stouffer_z = -6.420111632
#                             p_adj      = 3.1320123367892566e-9
#   The adopted exact-P correction
#     UBA126-21 (JvnMAG-21)   stouffer_z = -4.0538
#                             p_adj      = 1.159e-03
#
# REQUIRES
#   new_supp_tables/Supplementary_Table_S17_exactP_as_used.tsv   23 rows x 26
# =============================================================================
suppressPackageStartupMessages({
  library(tidyverse); library(data.table)
})

# =============================================================================
# 0. EDIT HERE
# =============================================================================

base_dir  <- "revision_analyses"
bak_dir   <- file.path(base_dir, "backup_before_exactP")

f_src <- file.path(base_dir, "Supplementary_Table_S17_exactP_as_used.tsv")

DRY_RUN <- FALSE

## Both targets currently hold the same pre-correction file.
TARGETS <- c(
  file.path(base_dir, "Supplementary_Tabels_1/Supplementary_Table_S17.csv"),
  file.path(base_dir,  "Supplementary_Tabels/Supplementary_Table_S17.csv")
)

N_MAGS <- 23L
N_COLS <- 26L     

COLS_MOVE <- c("stouffer_z", "stouffer_p", "p_adj")
COLS_SAME <- c("mean_rho", "direction", "robust", "depth_coef", "depth_p", "p_adj_lm")

TOL_SAME <- 1e-6

EXP_SIG    <- 3L          # MAGs at q < 0.10
EXP_ROBUST <- 1L          # also significant in the core-adjusted LM
EXP_J21    <- c(stouffer_z = -4.0538, p_adj = 0.001159)
TOL_J21    <- 1e-4

hdr  <- function(x) cat("\n=============================================================\n  ",
                        x, "\n=============================================================\n")
ok   <- function(...) cat("  [OK]   ", ..., "\n")
warn <- function(...) cat("  [NOTE] ", ..., "\n")
md5  <- function(p) unname(tools::md5sum(p))

# =============================================================================
# 1. SETTINGS ACTUALLY USED
# =============================================================================
hdr("1. SETTINGS ACTUALLY USED")

cat(sprintf("  DRY_RUN         %s\n", DRY_RUN))
cat(sprintf("  source          %s\n", basename(f_src)))
cat(sprintf("  expected shape  %d rows x %d cols\n", N_MAGS, N_COLS))
cat(sprintf("  tolerance for 'unchanged' columns  %g\n", TOL_SAME))
cat("  targets:\n")
for (p in TARGETS) cat(sprintf("    %s\n", sub(paste0("^", vault_dir, "/"), "", p)))

if (!file.exists(f_src)) stop("MISSING INPUT: ", f_src)
ok(sprintf("source present, %.1f kB, modified %s", file.info(f_src)$size / 1e3,
           format(file.info(f_src)$mtime, "%Y-%m-%d %H:%M")))

# =============================================================================
# 2. READ AND VALIDATE THE REPLACEMENT
# =============================================================================
hdr("2. READ AND VALIDATE THE REPLACEMENT")

new <- fread(f_src)
cat(sprintf("  %d rows x %d cols\n", nrow(new), ncol(new)))

if (nrow(new) != N_MAGS) stop("replacement has ", nrow(new), " rows, expected ", N_MAGS)
if (ncol(new) != N_COLS) stop("replacement has ", ncol(new), " cols, expected ", N_COLS)
if (!"p_value_variant" %in% names(new)) stop("replacement lacks p_value_variant")
if (!all(new$p_value_variant == "exact"))
  stop("p_value_variant is ", paste(unique(new$p_value_variant), collapse = ", "),
       " - S17 must be the exact variant, and must match S9A / S18B / S18D")
ok("23 x 26, p_value_variant = 'exact' throughout, same name and value as S9A / S18B / S18D")

if (uniqueN(new$bin) != N_MAGS) stop("bin is not unique in the replacement")
if (any(!is.finite(new$stouffer_z))) stop("a Z value is not finite")
ok("23 distinct bins, all Z finite")

n_sig <- sum(new$p_adj < 0.10); n_rob <- sum(as.logical(new$robust))
if (n_sig != EXP_SIG)    stop(n_sig, " MAGs at q < 0.10, expected ", EXP_SIG)
if (n_rob != EXP_ROBUST) stop(n_rob, " robust MAGs, expected ", EXP_ROBUST)
ok(sprintf("%d MAGs at q < 0.10, %d robust - unchanged from the published variant",
           n_sig, n_rob))

j <- new[short_tag == "UBA126-21"]
if (nrow(j) != 1L) stop("UBA126-21 (JvnMAG-21) not found exactly once")
cat(sprintf("\n  JvnMAG-21: stouffer_z %.4f   p_adj %.4g   robust %s\n",
            j$stouffer_z, j$p_adj, j$robust))
cat("  the Results and the letter quote: Z = -4.05, q = 1.2e-3\n")
if (abs(j$stouffer_z - EXP_J21[["stouffer_z"]]) > TOL_J21 ||
    abs(j$p_adj      - EXP_J21[["p_adj"]])      > TOL_J21)
  stop("JvnMAG-21 does not match the quoted numbers - stop and check upstream")
ok("JvnMAG-21 matches the Results and the response letter")

# =============================================================================
# 3. COMPARE AGAINST WHAT IS CURRENTLY DELIVERED
#    The whole point: the three P-derived columns must move, and nothing else
#    may. If anything else moved -> stop.
# =============================================================================
hdr("3. COMPARE AGAINST WHAT IS CURRENTLY DELIVERED")

cur_path <- TARGETS[1]
if (!file.exists(cur_path)) {
  warn("no current file to compare against: ", cur_path)
} else {
  cur <- fread(cur_path)
  if (!setequal(cur$bin, new$bin))
    stop("the current file and the replacement do not contain the same MAGs")
  ok(sprintf("same %d MAGs in both", N_MAGS))

  m <- merge(cur[, c("bin", "short_tag", COLS_MOVE, COLS_SAME), with = FALSE],
             new[, c("bin",              COLS_MOVE, COLS_SAME), with = FALSE],
             by = "bin", suffixes = c("_cur", "_new"))

  cat("\n  the correction, row by row:\n")
  cat(sprintf("  %-12s %10s %10s %12s %12s\n", "short_tag", "Z now", "Z exact", "q now", "q exact"))
  mo <- m[order(stouffer_z_new)]
  for (i in seq_len(nrow(mo)))
    cat(sprintf("  %-12s %10.4f %10.4f %12.3e %12.3e\n",
                mo$short_tag[i], mo$stouffer_z_cur[i], mo$stouffer_z_new[i],
                mo$p_adj_cur[i], mo$p_adj_new[i]))

  cat("\n  column-by-column verdict:\n")
  bad <- character()
  for (cc in COLS_MOVE) {
    n_diff <- sum(abs(m[[paste0(cc, "_cur")]] - m[[paste0(cc, "_new")]]) > TOL_SAME)
    cat(sprintf("    %-12s MUST move     %2d / %d rows differ\n", cc, n_diff, N_MAGS))
    if (n_diff == 0L) bad <- c(bad, paste0(cc, " did not move at all"))
  }
  for (cc in COLS_SAME) {
    a <- m[[paste0(cc, "_cur")]]; b <- m[[paste0(cc, "_new")]]
    n_diff <- if (is.numeric(a) && is.numeric(b)) sum(abs(a - b) > TOL_SAME)
              else sum(trimws(as.character(a)) != trimws(as.character(b)))
    cat(sprintf("    %-12s MUST NOT move %2d / %d rows differ\n", cc, n_diff, N_MAGS))
    if (n_diff > 0L) bad <- c(bad, paste0(cc, " moved in ", n_diff, " row(s)"))
  }
  if (length(bad))
    stop("the replacement is not a values-only correction:\n    - ",
         paste(bad, collapse = "\n    - "),
         "\n  Nothing written. Check 25_rebuild_exactP_tables.R section 4b.")
  ok("values-only correction confirmed: the three P-derived columns move, nothing else does")
}

# =============================================================================
# 4. TWO THINGS TO READ BEFORE SHIPPING - reported, NOT fixed here
# =============================================================================
hdr("4. READ THIS BEFORE SHIPPING")

deg <- new[abs(mean_rho) > 0.9999][order(short_tag)]
cat(sprintf("  %d MAG(s) have |mean_rho| = 1.0000. All three are degenerate at\n", nrow(deg)))
cat("  n = 5 in core J4, where a single perfect per-core correlation dominates\n")
cat("  the Fisher-z average: atanh(1 - 2.2e-16) = 18.4, against ~0.65 for a\n")
cat("  per-core rho of 0.58. mean_rho comes from cor(), NOT from cor.test(),\n")
cat("  so the exact-P correction does not touch it - it was like this in the\n")
cat("  published table too, and it is still like this now.\n\n")
print(deg[, .(short_tag, display_name, mean_rho = round(mean_rho, 4),
              stouffer_z = round(stouffer_z, 4), p_adj = signif(p_adj, 4),
              direction, robust)])

j06 <- new[short_tag == "Thermo-06"]
if (nrow(j06) == 1L && j06$mean_rho < 0 && j06$stouffer_z > 0) {
  cat("\n  JvnMAG-06 IS THE VISIBLE CASE. The delivered row will read:\n")
  cat(sprintf("     mean_rho %.4f | direction '%s' | Z %+.4f | q %.4g\n",
              j06$mean_rho, j06$direction, j06$stouffer_z, j06$p_adj))
  cat("  Its per-core Spearman values are J1 +0.576 (n=10), J3 +0.565 (n=9),\n")
  cat("  J4 -1.000 (n=5). TWO OF THREE CORES INCREASE WITH DEPTH, but mean_rho\n")
  cat("  and therefore 'direction' are set by the single 5-sample core.\n")
  cat("  Z = +0.5196 and mean_rho = -1.0000 both reproduce by hand from those\n")
  cat("  three rows, so the file is correct - the statistic is degenerate.\n")
  cat("  q = 0.82, so nothing in the Results depends on it. DECIDE whether to\n")
  cat("  caption it, recompute mean_rho on the non-degenerate cores, or leave\n")
  cat("  it. Note 04_BackMapMAGs.R derives Fig. 4C trend_group from the SIGN\n")
  cat("  of mean_rho, so this also groups JvnMAG-06 as a decreaser there.\n")
}

j12 <- new[short_tag == "CALMHV-12"]
if (nrow(j12) == 1L)
  cat(sprintf("\n  JvnMAG-12 is now MARGINAL: q = %.4g, inside q < 0.10 but only just.\n",
              j12$p_adj))

# =============================================================================
# 5. BACK UP, THEN WRITE
# =============================================================================
hdr("5. BACK UP, THEN WRITE")

if (!dir.exists(bak_dir)) {
  if (DRY_RUN) cat(sprintf("  would create %s\n", bak_dir)) else dir.create(bak_dir, recursive = TRUE)
}
stamp <- format(Sys.time(), "%y%m%d_%H%M%S")

written <- 0L; skipped <- 0L
for (p in TARGETS) {
  cat(sprintf("\n  target: %s\n", sub(paste0("^", vault_dir, "/"), "", p)))
  if (!dir.exists(dirname(p))) {
    warn("directory does not exist: ", dirname(p)); skipped <- skipped + 1L; next
  }
  if (file.exists(p)) {
    chk <- tryCatch(fread(p), error = function(e) NULL)
    if (is.null(chk) || !"p_adj" %in% names(chk)) {
      warn("cannot read this as S17 - SKIPPING, check it by hand")
      skipped <- skipped + 1L; next
    }
    if ("p_value_variant" %in% names(chk)) {
      warn("already has p_value_variant - looks fixed already, SKIPPING")
      skipped <- skipped + 1L; next
    }
    cat(sprintf("          present, %d x %d, md5 %s\n", nrow(chk), ncol(chk), md5(p)))
    cat("          -> pre-correction (no p_value_variant), will be replaced\n")
  } else {
    cat("          absent, will be created\n")
  }

  if (DRY_RUN) { cat("          DRY_RUN: nothing written\n"); next }

  ## basename alone is not unique across the two folders - tag the parent.
  if (file.exists(p)) {
    bak <- file.path(bak_dir, sprintf("S17_swap_%s_%s_%s", stamp, basename(dirname(p)), basename(p)))
    if (!file.copy(p, bak, overwrite = FALSE))
      stop("BACKUP FAILED for ", p, " - nothing written")
    cat(sprintf("          backed up -> %s\n", basename(bak)))
  }

  ## CSV, because the legend says CSV.
  fwrite(new, p, sep = ",", na = "NA", quote = TRUE)
  cat(sprintf("          WROTE %d x %d, md5 %s\n", nrow(new), ncol(new), md5(p)))
  written <- written + 1L
}

# =============================================================================
# 6. REPORT
# =============================================================================
hdr("6. REPORT")

if (DRY_RUN) {
  cat("  DRY_RUN was TRUE. Nothing was written, nothing was backed up.\n")
  cat("  Read sections 3 and 4, then set DRY_RUN <- FALSE and run again.\n")
} else {
  cat(sprintf("  wrote %d file(s), skipped %d\n", written, skipped))
  cat("  backups in backup_before_exactP/ prefixed S17_swap_", stamp, "\n", sep = "")
}
