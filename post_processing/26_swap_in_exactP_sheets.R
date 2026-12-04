# =============================================================================
# 26_swap_in_exactP_sheets.R
#
# PURPOSE
#   Replace the uncorrected sheets in the published workbooks with the exact-P
#   versions built by 25_rebuild_exactP_tables.R:
#     Supplementary_Table_S18.xlsx   S18B_KO_depth_analysis   276 robust -> 254
#                                    S18D_pathway_depth        72 sig    -> 45
#     Supplementary_Table_S9.xlsx    S9A_depth_stouffer        13 robust -> 14
#   Every other sheet is left exactly as it is.
#
#   1. DRY_RUN <- TRUE by default. Run it once, read the log, then set FALSE.
#
#
# REQUIRES
#   Supplementary_Table_S18B_exactP_as_used.tsv   3,478 rows
#   Supplementary_Table_S18D_exactP_as_used.tsv     172 rows
#   Supplementary_Table_S9A_exactP_as_used.tsv      158 rows
#
# =============================================================================
suppressPackageStartupMessages({
  library(data.table); library(openxlsx)
})

# =============================================================================
# 0. EDIT HERE
# =============================================================================


supp_dir <- "Supplementary_Tables"
new_dir  <- file.path("new_supp_tables")
bak_dir  <- file.path("backup_before_exactP")

DRY_RUN <- TRUE          # set FALSE to actually write


JOBS <- list(
  list(xlsx = "Supplementary_Table_S18.xlsx", sheet = "S18B_KO_depth_analysis",
       src = "Supplementary_Table_S18B_exactP_as_used.tsv", n_rows = 3478L,
       col = "robust", old = 276L, new = 254L),
  list(xlsx = "Supplementary_Table_S18.xlsx", sheet = "S18D_pathway_depth",
       src = "Supplementary_Table_S18D_exactP_as_used.tsv", n_rows = 172L,
       col = NA,       old = 72L,  new = 45L),   # counted on q < 0.10, see below
  list(xlsx = "Supplementary_Table_S9.xlsx",  sheet = "S9A_depth_stouffer",
       src = "Supplementary_Table_S9A_exactP_as_used.tsv",  n_rows = 158L,
       col = "robust", old = 13L,  new = 14L)
)
SIG_CUT <- 0.10

hdr <- function(x) cat("\n=============================================================\n  ",
                       x, "\n=============================================================\n")
ok <- function(...) cat("  [OK]   ", ..., "\n")

count_flag <- function(dt, col) {
  if (!is.na(col) && col %in% names(dt)) return(sum(dt[[col]] %in% c(TRUE, 1, "1", "TRUE")))
  qcol <- intersect(c("q", "p_adj_pw", "p_adj"), names(dt))
  if (!length(qcol)) return(NA_integer_)
  sum(suppressWarnings(as.numeric(dt[[qcol[1]]])) < SIG_CUT, na.rm = TRUE)
}

cat("=============================================================\n")
cat(" 26_swap_in_exactP_sheets.R   DRY_RUN =", DRY_RUN, "\n")
cat("=============================================================\n")
if (DRY_RUN) cat("  nothing will be written. Set DRY_RUN <- FALSE to apply.\n")

# =============================================================================
# 1. CHECK EVERYTHING BEFORE TOUCHING ANYTHING
# =============================================================================
hdr("1. PRE-FLIGHT")

if (!dir.exists(bak_dir)) dir.create(bak_dir, recursive = TRUE)
plan <- list()

for (j in JOBS) {
  xp <- file.path(supp_dir, j$xlsx); sp <- file.path(new_dir, j$src)
  if (!file.exists(xp)) stop("MISSING workbook: ", xp)
  if (!file.exists(sp)) stop("MISSING replacement: ", sp)

  wb <- loadWorkbook(xp)
  if (!j$sheet %in% names(wb))
    stop("sheet '", j$sheet, "' not in ", j$xlsx, ". Sheets: ", paste(names(wb), collapse = ", "))

  cur <- as.data.table(readWorkbook(xp, sheet = j$sheet, startRow = 1, detectDates = FALSE))
  ## the published S18/S9 sheets carry a title row; find the real header
  if (!any(c("KO","taxon","pathway") %in% names(cur)))
    cur <- as.data.table(readWorkbook(xp, sheet = j$sheet, startRow = 3, detectDates = FALSE))
  cur_n <- count_flag(cur, j$col)

  new <- fread(sp)
  if (nrow(new) != j$n_rows)
    stop(j$src, " has ", nrow(new), " rows, expected ", j$n_rows)

  ## match the published scope: keep only significant rows where the published
  ## sheet was filtered that way. S18B is NOT filtered (all 3,478 rows), so it
  ## is left whole.
  if (MATCH_PUBLISHED_SCOPE && nrow(cur) < j$n_rows) {
    qcol <- intersect(c("q", "p_adj_pw", "p_adj"), names(new))[1]
    before <- nrow(new)
    new <- new[suppressWarnings(as.numeric(get(qcol))) < SIG_CUT]
    cat(sprintf("    scope: published sheet has %d rows, filtering the rebuild on %s < %.2f: %d -> %d\n",
                nrow(cur), qcol, SIG_CUT, before, nrow(new)))
    if (nrow(new) != nrow(cur))
      cat(sprintf("    NOTE row count changes %d -> %d; the membership changed with the correction\n",
                  nrow(cur), nrow(new)))
  }
  new_n <- count_flag(new, j$col)

  cat(sprintf("\n  %s :: %s\n", j$xlsx, j$sheet))
  cat(sprintf("    current  %5d rows, flagged %s   (uncorrected value: %d)\n",
              nrow(cur), ifelse(is.na(cur_n), "?", cur_n), j$old))
  cat(sprintf("    new      %5d rows, flagged %s   (corrected value:   %d)\n",
              nrow(new), ifelse(is.na(new_n), "?", new_n), j$new))

  if (!is.na(new_n) && new_n != j$new)
    stop("the replacement gives ", new_n, " flagged, expected ", j$new,
         " - rerun 25_rebuild_exactP_tables.R")
  if (!is.na(cur_n) && cur_n == j$new) {
    cat("    -> already swapped. SKIPPING this sheet.\n"); next
  }
  if (!is.na(cur_n) && cur_n != j$old)
    stop("the sheet in the workbook has ", cur_n, " flagged, expected the uncorrected ",
         j$old, ". Something else has changed it - stopping rather than overwriting.")
  ok("safe to replace")
  plan[[length(plan)+1]] <- c(j, list(new = new))
}

if (!length(plan)) { cat("\n  nothing to do.\n"); quit(save = "no") }

# =============================================================================
# 2. BACKUP
# =============================================================================
hdr("2. BACKUP")

stamp <- format(Sys.time(), "%Y%m%d_%H%M%S")
for (x in unique(vapply(plan, function(j) j$xlsx, character(1)))) {
  src <- file.path(supp_dir, x)
  dst <- file.path(bak_dir, sub("\\.xlsx$", paste0("_", stamp, ".xlsx"), x))
  if (DRY_RUN) { cat(sprintf("  would back up %s -> %s\n", x, basename(dst))); next }
  if (!file.copy(src, dst, overwrite = FALSE)) stop("BACKUP FAILED for ", x, " - not proceeding")
  if (file.info(dst)$size != file.info(src)$size) stop("backup size mismatch for ", x)
  ok(sprintf("%s -> %s", x, basename(dst)))
}

# =============================================================================
# 3. SWAP
# =============================================================================
hdr("3. SWAP")

for (x in unique(vapply(plan, function(j) j$xlsx, character(1)))) {
  xp <- file.path(supp_dir, x)
  wb <- loadWorkbook(xp)
  original_order <- names(wb)
  jobs_x <- Filter(function(j) j$xlsx == x, plan)

  for (j in jobs_x) {
    if (DRY_RUN) { cat(sprintf("  would replace %s :: %s (%d rows)\n", x, j$sheet, nrow(j$new))); next }
    removeWorksheet(wb, j$sheet)
    addWorksheet(wb, j$sheet)
    writeData(wb, j$sheet, j$new)
  }
  if (DRY_RUN) next

  ## restore the original sheet order
  worksheetOrder(wb) <- match(original_order, names(wb))
  saveWorkbook(wb, xp, overwrite = TRUE)

  chk <- loadWorkbook(xp)
  if (!identical(names(chk), original_order))
    stop("sheet order or set changed in ", x, ": ", paste(names(chk), collapse = ", "))
  ok(sprintf("%s saved, %d sheets, order preserved", x, length(names(chk))))

  for (j in jobs_x) {
    v <- as.data.table(readWorkbook(xp, sheet = j$sheet))
    n <- count_flag(v, j$col)
    if (!MATCH_PUBLISHED_SCOPE && nrow(v) != j$n_rows)
      stop(j$sheet, " saved with ", nrow(v), " rows")
    if (!is.na(n) && n != j$new) stop(j$sheet, " saved with ", n, " flagged, expected ", j$new)
    ok(sprintf("%s verified in the saved file: %d rows, %s flagged",
               j$sheet, nrow(v), ifelse(is.na(n), "?", n)))
  }
}

cat("\n")
if (DRY_RUN) {
  cat("  DRY RUN complete. Nothing was written. Set DRY_RUN <- FALSE and re-run.\n")
} else {
  cat("  Done. Backups are in", bak_dir, "\n")
  cat("  REMEMBER: the Results text must now say 14 robust genera, 254 (7.3%) robust\n")
  cat("  KOs and 45 significant pathways, and S18C still describes the old set.\n")
}
cat("\n=== 26_swap_in_exactP_sheets.R complete ===\n")
