# =============================================================================
# 25_rebuild_exactP_tables.R
#
# PURPOSE
#   Rebuild the published depth-trend tables under the ADOPTED exact small-n P
#   correction, so the tables agree with the text:
#     S9A   per-genus depth trends        13 robust -> 14
#     S18B  per-KO depth trends          276 robust -> 254
#     S18D  pathway depth-trend summary   72 significant -> 45 (44 up, 1 down)
#     S17   per-MAG depth trends          counts unchanged, but every Z and q moves
#   and report exactly what S18C would need, which cannot be rebuilt from the
#   files in this workspace (see section 5).
#
#   degenerate perfect correlations are corrected
#   with "exact small-n P, not by dropping the site". That correction changes the
#   per-core P that feeds Stouffer, so it changes stouffer_z, p_adj and the
#   robust flag. The published tables still carry the UNCORRECTED values:
#   S9A has 13 robust genera, S18B has 276 robust KOs, S18D has 72 significant
#   pathways. The response letter commits to the corrected pathway counts
#   (172 tested, 45 significant, 44 up, 1 down), so the tables and the letter
#   currently disagree.
#
# REQUIRES  all in ouput_q1_check/
#   DIAG_audit_genus_all_variants_as_used.tsv      474 rows = 158 x 3 variants
#   DIAG_audit_ko_all_variants_as_used.tsv      10,382 rows
#   DIAG_audit_pathway_all_variants_as_used.tsv    516 rows = 172 x 3
#   DIAG_audit_genus_counts_as_used.tsv / _ko_ / _pathway_   the count checks
#   261119_DIAG_rankviolations_robust_KO.csv       LOO, published set only
#
# OUTPUT  new_supp_tables/Supplementary_Table_{S9A,S18B,S18D}_exactP_as_used.tsv
# =============================================================================
suppressPackageStartupMessages({
  library(tidyverse); library(data.table)
})

# =============================================================================
# 0. EDIT HERE
# =============================================================================

base_dir <- "revision_analyses"
q1_dir   <- file.path(base_dir)
out_dir  <- file.path(base_dir, "new_supp_tables")

VARIANT <- "exact"      # the adopted correction. "published" reproduces the originals.

## what the exact variant must produce. A mismatch stops the script.
EXP_GENUS_TESTED <- 158L; EXP_GENUS_SIG <- 16L; EXP_GENUS_ROBUST <- 14L
EXP_KO_TESTED    <- 3478L; EXP_KO_SIG   <- 400L; EXP_KO_ROBUST   <- 254L
EXP_PW_TESTED    <- 172L; EXP_PW_SIG    <- 45L;  EXP_PW_UP       <- 44L; EXP_PW_DOWN <- 1L
SIG_CUT <- 0.10

hdr <- function(x) cat("\n=============================================================\n  ",
                       x, "\n=============================================================\n")
ok <- function(...) cat("  [OK]   ", ..., "\n")
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

f <- function(n) file.path(q1_dir, n)
paths <- c(genus = f("DIAG_audit_genus_all_variants_as_used.tsv"),
           ko    = f("DIAG_audit_ko_all_variants_as_used.tsv"),
           pw    = f("DIAG_audit_pathway_all_variants_as_used.tsv"),
           cg    = f("DIAG_audit_genus_counts_as_used.tsv"),
           ck    = f("DIAG_audit_ko_counts_as_used.tsv"),
           cp    = f("DIAG_audit_pathway_counts_as_used.tsv"),
           mag   = f("DIAG_audit_mag_all_variants_as_used.tsv"),
           s17   = "Supplementary_Tables/Supplementary_Table_S17.csv",
           loo   = f("261119_DIAG_rankviolations_robust_KO.csv"))

# =============================================================================
# 1. INVENTORY, and the published-vs-exact comparison printed in full
# =============================================================================
hdr("1. INVENTORY")

for (p in paths) if (!file.exists(p)) stop("MISSING INPUT: ", p)
for (nm in names(paths))
  ok(sprintf("%-46s %7.1f kB", basename(paths[[nm]]), file.info(paths[[nm]])$size/1e3))

genus <- fread(paths[["genus"]]); ko <- fread(paths[["ko"]]); pw <- fread(paths[["pw"]])
cat("\n  the correction, as the audit recorded it:\n")
cat("  -- genus --\n");   print(fread(paths[["cg"]]))
cat("  -- KO --\n");      print(fread(paths[["ck"]]))
cat("  -- pathway --\n"); print(fread(paths[["cp"]]))

if (!VARIANT %in% genus$variant) stop("variant '", VARIANT, "' absent from the genus audit")
ok(sprintf("variant in use: %s", VARIANT))

# =============================================================================
# 2. S9A - per-genus depth trends
# =============================================================================
hdr("2. S9A")

g <- genus[variant == VARIANT]
if (nrow(g) != EXP_GENUS_TESTED)
  stop("S9A has ", nrow(g), " genera, expected ", EXP_GENUS_TESTED)
n_sig <- g[p_adj < SIG_CUT, .N]; n_rob <- g[robust == TRUE, .N]
cat(sprintf("  genera tested %d | significant (q < %.2f) %d | robust %d\n",
            nrow(g), SIG_CUT, n_sig, n_rob))
if (n_sig != EXP_GENUS_SIG)    stop("significant genera: ", n_sig, ", expected ", EXP_GENUS_SIG)
if (n_rob != EXP_GENUS_ROBUST) stop("robust genera: ", n_rob, ", expected ", EXP_GENUS_ROBUST)
ok(sprintf("16 significant, %d robust - the corrected count", n_rob))

s9a <- g[, .(taxon, n_cores = n_sites, cores_used = sites_used,
             mean_rho = round(mean_rho, 4),
             stouffer_z = round(stouffer_z, 4),
             stouffer_p = signif(stouffer_p, 4),
             q = signif(p_adj, 4),
             direction,
             depth_coef = round(depth_coef, 4),
             depth_p = signif(depth_p, 4),
             q_lm = signif(p_adj_lm, 4),
             robust,
             p_value_variant = VARIANT)][order(q, -abs(mean_rho))]
cat("\n  the robust genera:\n    ", paste(s9a[robust == TRUE, taxon], collapse = ", "), "\n")

## which genus the correction adds, named so the Results can be checked
pubrob <- genus[variant == "published" & robust == TRUE, taxon]
gained <- setdiff(s9a[robust == TRUE, taxon], pubrob)
lost   <- setdiff(pubrob, s9a[robust == TRUE, taxon])
cat(sprintf("\n  gained vs published: %s\n", if (length(gained)) paste(gained, collapse = ", ") else "none"))
cat(sprintf("  lost   vs published: %s\n", if (length(lost))   paste(lost,   collapse = ", ") else "none"))
cat("  -> check whether the gained genus has a suitable reference genome; the\n")
cat("     Results sentence '12 had suitable reference genomes' was counted on 13.\n")

fwrite(s9a, file.path(out_dir, "Supplementary_Table_S9A_exactP_as_used.tsv"),
       sep = "\t", na = "NA", quote = FALSE)
cat(sprintf("  wrote Supplementary_Table_S9A_exactP_as_used.tsv (%d rows)\n", nrow(s9a)))

# =============================================================================
# 3. S18B - per-KO depth trends
# =============================================================================
hdr("3. S18B")

k <- ko[variant == VARIANT]
if (nrow(k) != EXP_KO_TESTED) stop("S18B has ", nrow(k), " KOs, expected ", EXP_KO_TESTED)
n_sig <- k[p_adj < SIG_CUT, .N]; n_rob <- k[robust == TRUE, .N]
cat(sprintf("  KOs tested %d | significant %d | robust %d\n", nrow(k), n_sig, n_rob))
if (n_sig != EXP_KO_SIG)    stop("significant KOs: ", n_sig, ", expected ", EXP_KO_SIG)
if (n_rob != EXP_KO_ROBUST) stop("robust KOs: ", n_rob, ", expected ", EXP_KO_ROBUST)
ok(sprintf("%d robust of %d tested = %.2f%% - the corrected value for the Results",
           n_rob, nrow(k), 100*n_rob/nrow(k)))

s18b <- k[, .(KO = feature, n_cores = n_sites,
              mean_rho = round(mean_rho, 4),
              stouffer_z = round(stouffer_z, 4),
              stouffer_p = signif(stouffer_p, 4),
              q = signif(p_adj, 4),
              direction,
              depth_coef = round(depth_coef, 4),
              depth_p = signif(depth_p, 4),
              q_lm = signif(p_adj_lm, 4),
              lm_direction, direction_agree, robust,
              p_value_variant = VARIANT)][order(q, -abs(mean_rho))]
fwrite(s18b, file.path(out_dir, "Supplementary_Table_S18B_exactP_as_used.tsv"),
       sep = "\t", na = "NA", quote = FALSE)
cat(sprintf("  wrote Supplementary_Table_S18B_exactP_as_used.tsv (%d rows)\n", nrow(s18b)))

# =============================================================================
# 4. S18D - pathway depth-trend summary
# =============================================================================
hdr("4. S18D")

p <- pw[variant == VARIANT]
if (nrow(p) != EXP_PW_TESTED) stop("S18D has ", nrow(p), " pathways, expected ", EXP_PW_TESTED)
sig <- p[p_adj_pw < SIG_CUT]
n_up <- sig[grepl("ncreas", direction), .N]; n_dn <- nrow(sig) - n_up
cat(sprintf("  pathways tested %d | significant %d | increasing %d | decreasing %d\n",
            nrow(p), nrow(sig), n_up, n_dn))
if (nrow(sig) != EXP_PW_SIG) stop("significant pathways: ", nrow(sig), ", expected ", EXP_PW_SIG)
if (n_up != EXP_PW_UP || n_dn != EXP_PW_DOWN)
  stop("direction split is ", n_up, " up / ", n_dn, " down, expected ",
       EXP_PW_UP, " / ", EXP_PW_DOWN)
ok("172 tested, 45 significant, 44 up, 1 down - exactly what the letter commits to")

s18d <- p[, .(pathway, n_KO_tested, n_KO_sig, n_KO_robust,
              mean_rho = round(mean_rho, 4),
              pathway_z = round(pathway_z, 4),
              pathway_p = signif(pathway_p, 4),
              q = signif(p_adj_pw, 4),
              direction,
              significant = p_adj_pw < SIG_CUT,
              p_value_variant = VARIANT)][order(q, -abs(mean_rho))]
fwrite(s18d, file.path(out_dir, "Supplementary_Table_S18D_exactP_as_used.tsv"),
       sep = "\t", na = "NA", quote = FALSE)
cat(sprintf("  wrote Supplementary_Table_S18D_exactP_as_used.tsv (%d rows)\n", nrow(s18d)))

# =============================================================================
# 4b. S17 - per-MAG depth trends
# =============================================================================
hdr("4b. S17")

## The MAG layer's COUNTS do not move: 3 significant and 1 robust under both
## variants, and it is the SAME 3 MAGs (checked 2026-11-30). But every one of
## the 23 Z and q values does move - JvnMAG_21 goes from Z = -6.42, q = 3.1e-9
## to Z = -4.05, q = 1.2e-3. So S17 needs updating even though no verdict
## changes, and the manuscript currently carries a splice of both values.
##
## Only stouffer_z, stouffer_p and p_adj are replaced. depth_coef, depth_p and
## p_adj_lm come from the linear model, which the exact-P correction does not
## touch, and p_adj_lm's BH denominator is unchanged because the significant
## subset is identical. Taxonomy and labels are kept from the published table.

mag <- fread(paths[["mag"]])
s17_pub <- fread(paths[["s17"]], skip = 2)
if (nrow(s17_pub) != 23L) stop("published S17 has ", nrow(s17_pub), " rows, expected 23")
for (nm in c("bin", "stouffer_z", "stouffer_p", "p_adj", "robust"))
  if (!nm %in% names(s17_pub)) stop("published S17 lacks column: ", nm)

me <- mag[variant == VARIANT, .(bin = feature, z_new = stouffer_z,
                                p_new = stouffer_p, q_new = p_adj, n_new = n_sites)]
mp <- mag[variant == "published", .(bin = feature, q_old = p_adj)]
if (nrow(me) != 23L) stop("the exact MAG audit has ", nrow(me), " rows, expected 23")

s17 <- merge(s17_pub, me, by = "bin")
if (nrow(s17) != 23L)
  stop("only ", nrow(s17), " of 23 MAGs matched between the published S17 and the audit",
       " - the bin keys disagree")
ok("all 23 MAGs matched on the bin key")

## the verdicts must not move
sig_old <- s17[p_adj     < SIG_CUT, bin]
sig_new <- s17[q_new     < SIG_CUT, bin]
if (!identical(sort(sig_old), sort(sig_new)))
  stop("the significant MAG set changes under the correction - stop and look before writing")
ok(sprintf("significant set unchanged: %d MAGs", length(sig_new)))

cat(sprintf("
  largest change in Z: %.3f
", max(abs(s17$z_new - s17$stouffer_z))))
cat("  the three significant MAGs:
")
print(s17[q_new < SIG_CUT, .(bin = substr(bin, 25, 50),
                             z_published = round(stouffer_z, 3), z_exact = round(z_new, 3),
                             q_published = signif(p_adj, 3),     q_exact = signif(q_new, 3))])

s17[, `:=`(stouffer_z = round(z_new, 4), stouffer_p = signif(p_new, 4),
           p_adj = signif(q_new, 4), n_sites = n_new, p_value_variant = VARIANT)]
s17[, c("z_new", "p_new", "q_new", "n_new") := NULL]
fwrite(s17, file.path(out_dir, "Supplementary_Table_S17_exactP_as_used.tsv"),
       sep = "\t", na = "NA", quote = FALSE)
cat(sprintf("\n  wrote Supplementary_Table_S17_exactP_as_used.tsv (%d rows x %d cols)\n",
            nrow(s17), ncol(s17)))

