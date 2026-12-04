# =============================================================================
# 12_patch_S23F_labels.R
#
# PURPOSE
#   Fix two problems in Supplementary Table S23F (sheet S23F_fisher_stats):
#     (1) the gene labels are crossed against the manuscript's. S23F ships
#         "ModA (K15495)", "ModB (K15497)", "ModC (K15496)", while MS 0072
#         calls them wtpA (K15495), wtpB (K15496), wtpC (K15497). 
#     (2) odds_ratio is "#NUM!" in all six rows. fisher.test()$estimate
#         returns Inf wherever a cell is zero, and Excel renders Inf as an
#         error. Submitted as-is the table shows six error cells.
#
# THIS IS A PATCH, NOT A SCRIPT
#   It replaces ONE block of 04_Methanoregula_ModABC.R, lines 215-225 as of
#   2026-11-27 (the `fisher_stats <- bind_rows(...)` pipeline). 
#
# CHANGES FROM THE CURRENT BLOCK
#   + feature renamed from Mod* to wtp* by KO accession
#   + note's "Full ModABC" match updated to the new feature name
#   + note's "not independent of ModABC" wording updated to wtpABC
#   + odds_ratio dropped
#   = every p, p_bonferroni and count is untouched
# =============================================================================

## ---- REPLACED in 04_Methanoregula_ModABC_revision.R  -------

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
    note = case_when(
      str_detect(feature, "^Full WtpABC")  ~ "headline co-occurrence test",
      str_detect(feature, "hypothetical")  ~ "operon-adjacent; not independent of wtpABC",
      TRUE                                 ~ "single-component test"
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
