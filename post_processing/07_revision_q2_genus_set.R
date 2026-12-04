# =============================================================================
# 07_revision_q2_genus_set.R
#
# PURPOSE
#
#   THE ORDINATION DID NOT USE THE 58 GENERA THE TEXT DESCRIBES.
#   `02_competitive_mapping.R:1633` sets `min_samples_pass <- 1`, so
#   `auth_genera` is "damage-authenticated in >= 1 sample" = 85 genera.
#   Intersected with the 158-genus count matrix that gives 61, and the
#   >= 3-sample prevalence filter then drops nothing (61 -> 61). Of those 61,
#   only 44 are authenticated in >= 2 samples; 17 are single-sample hits.
#   MS:4462's "58 of 158 genera were damage-authenticated in at least two
#   samples" is itself CORRECT (S10, n_pass >= 2 = 58, checked) - but Fig 2A,
#   Table S11A and the 14.2% / 10.9% values rest on the looser 61-genus set.
#
#   SECOND FAULT, same family. `02_competitive_mapping.R:80` sets
#       excl_genera_kitome <- file.path(base_dir, ".../Kitome_data.xlsx")
#   a FILE PATH, never read. So `genus %in% excl_genera_kitome` is always
#   FALSE and the kitome screen never executes, although `:948` prints
#   "kitome and implausible excluded". Two of the 61 - Burkholderia and
#   Caulobacter - are on that list and were never flagged. This script reads
#   the list properly and shows what difference it makes.
#
# =============================================================================
suppressPackageStartupMessages({
  library(tidyverse); library(vegan); library(readxl)
})

# =============================================================================
# 0. EDIT HERE - every path, threshold and choice this script makes
# =============================================================================

base_dir  <- "revision_analyses"
repo_dir  <- "github"
out_tab   <- file.path(base_dir, "ouput_marginal")
out_fig   <- file.path(out_tab, "figures")

x_counts_path <- file.path(base_dir, "261119_prok_genus_x_counts.rds")
meta_path     <- file.path(base_dir, "MAG_meta.rds")
s10_path      <- file.path(repo_dir, "Supplementary_Tables/Supplementary_Table_S10.csv")
kitome_path   <- file.path(repo_dir, "my_tables/Kitome_data.xlsx")

s10_skip   <- 2      # S10's header is on row 3; the first two rows are a title block
prev_min   <- 3      # 02:1679 - genus must be present in >= this many samples
n_perm     <- 9999   # 02:1698
cap_seed   <- 1      # 02:1693
sig_cut    <- 0.10

## The published value these are compared against (S11A / MS:4251-4691 area).
## Change only if the manuscript changes.
ms_pct_env   <- 14.2
ms_pct_depth <- 10.9

cat("=============================================================\n")
cat(" 07_revision_q2_genus_set.R - settings as used\n")
cat("=============================================================\n")
cat("  prevalence filter :", prev_min, " permutations:", n_perm, " seed:", cap_seed, "\n")
cat("  compared against  : S11A", ms_pct_env, "% env /", ms_pct_depth, "% depth\n\n")

if (!dir.exists(out_tab)) dir.create(out_tab, recursive = TRUE)
if (!dir.exists(out_fig)) dir.create(out_fig, recursive = TRUE)

theme_q2 <- theme_bw(base_size = 11) +
  theme(panel.grid.minor = element_blank(),
        strip.background = element_rect(fill = "grey95", colour = NA),
        legend.position  = "bottom")

hdr <- function(x) cat("\n=============================================================\n  ",
                       x, "\n=============================================================\n")

# =============================================================================
# 1. LOAD AND GUARD
# =============================================================================
hdr("1. LOAD")

X_counts <- readRDS(x_counts_path)
meta_all <- readRDS(meta_path)
s10      <- read.csv(s10_path, skip = s10_skip, check.names = FALSE)
kitome   <- read_excel(kitome_path, sheet = 1)

if (!is.matrix(X_counts)) stop("X_counts must be a matrix, is ", class(X_counts)[1])
if (ncol(X_counts) != 158)
  warning("X_counts has ", ncol(X_counts), " genera, expected the 158-genus matrix")
if (!"damage_authenticated" %in% names(s10))
  stop("S10 has no 'damage_authenticated' column. Columns: ",
       paste(names(s10), collapse = ", "))

meta <- meta_all %>%
  select(sample, site = Site_clean, env = EnvironmentCombined, depth = depth_mid_cm) %>%
  filter(sample %in% rownames(X_counts)) %>%
  arrange(match(sample, rownames(X_counts)))
if (!identical(meta$sample, rownames(X_counts)))
  stop("meta could not be aligned to X_counts rownames.")
meta <- meta %>% mutate(env = factor(env, levels = c("Marine", "Transient", "Freshwater")),
                        site = factor(site))

cat("  X_counts :", nrow(X_counts), "samples x", ncol(X_counts), "genera\n")
cat("  meta     :", nrow(meta), "samples aligned\n")
cat("  design   :\n"); print(table(meta$env, meta$site))

## Per-genus authentication counts, exactly as 02:1635-1639
n_pass_tbl <- s10 %>%
  group_by(genus) %>%
  summarise(n_pass = sum(as.logical(damage_authenticated), na.rm = TRUE), .groups = "drop")
cat("\n  S10 :", nrow(s10), "rows,", nrow(n_pass_tbl), "genera\n")
cat("  n_pass >= 1 :", sum(n_pass_tbl$n_pass >= 1),
    " | >= 2 :", sum(n_pass_tbl$n_pass >= 2),
    " | >= 3 :", sum(n_pass_tbl$n_pass >= 3), "\n")

## THE KITOME FIX. 02:80 assigns a file path, so `genus %in% excl_genera_kitome`
## is always FALSE. Here the list is actually read and reduced to genus level.
## The list is species-level, so one contaminant species excludes a whole genus -
## conservative in one direction, crude in the other. Say so if it is used.
kitome_genera <- kitome %>% pull(Species) %>% word(1) %>% unique() %>% sort()
cat("\n  kitome list:", nrow(kitome), "species ->", length(kitome_genera), "genera\n")
cat("  ", paste(kitome_genera, collapse = ", "), "\n")

# =============================================================================
# 2. THE FOUR GENUS SETS
# =============================================================================
hdr("2. GENUS SETS")

in_X <- colnames(X_counts)
set_of <- function(min_pass, drop_kitome) {
  g <- n_pass_tbl$genus[n_pass_tbl$n_pass >= min_pass]
  g <- intersect(in_X, g)                                   # 02:1647
  if (drop_kitome) g <- setdiff(g, kitome_genera)
  sort(g)
}

sets <- list(
  `A: n_pass >= 1 (as published)`           = set_of(1, FALSE),
  `B: n_pass >= 2 (as MS:4462 describes)`   = set_of(2, FALSE),
  `C: n_pass >= 2, kitome removed`          = set_of(2, TRUE),
  `D: n_pass >= 1, kitome removed`          = set_of(1, TRUE)
)
for (nm in names(sets)) cat(sprintf("  %-40s %3d genera\n", nm, length(sets[[nm]])))

kit_in_A <- intersect(sets[[1]], kitome_genera)
cat("\n  kitome genera inside set A:", length(kit_in_A), "-",
    paste(kit_in_A, collapse = ", "), "\n")

membership <- tibble(genus = sort(union(in_X, n_pass_tbl$genus))) %>%
  left_join(n_pass_tbl, by = "genus") %>%
  mutate(n_pass     = replace_na(n_pass, 0L),
         in_X_counts = genus %in% in_X,
         in_kitome   = genus %in% kitome_genera,
         set_A = genus %in% sets[[1]], set_B = genus %in% sets[[2]],
         set_C = genus %in% sets[[3]], set_D = genus %in% sets[[4]])

# =============================================================================
# 3. THE PUBLISHED dbRDA, RUN ON EACH SET
#    Every step copied from 02:1657-1701. Only the input set varies.
# =============================================================================
hdr("3. PARTIAL dbRDA PER SET")

run_set <- function(genus_vec, label) {
  Xc   <- X_counts[, genus_vec, drop = FALSE]               # 02:1657
  libs <- rowSums(Xc)                                       # 02:1658
  n_zero_lib <- sum(libs == 0)
  Xr   <- sweep(Xc, 1, ifelse(libs == 0, 1, libs), "/")     # 02:1665
  prev <- colSums(Xr > 0)                                   # 02:1678
  Xr   <- Xr[, prev >= prev_min, drop = FALSE]              # 02:1679

  D <- vegdist(Xr, method = "bray")                         # 02:1691
  set.seed(cap_seed)                                        # 02:1693
  cap <- capscale(D ~ env + depth + Condition(site),
                  data = meta, sqrt.dist = TRUE)            # 02:1694
  tr  <- anova(cap, by = "terms", permutations = n_perm)     # 02:1698

  ## marginal adjusted R2, n
  ## (099_community_testing_all.R:899-920): full adjR2 minus reduced adjR2
  full    <- RsquareAdj(cap)$adj.r.squared
  no_env  <- RsquareAdj(capscale(D ~ depth + Condition(site), data = meta,
                                 sqrt.dist = TRUE))$adj.r.squared
  no_dep  <- RsquareAdj(capscale(D ~ env + Condition(site), data = meta,
                                 sqrt.dist = TRUE))$adj.r.squared

  tibble(
    set            = label,
    n_genera_in    = length(genus_vec),
    n_genera_used  = ncol(Xr),
    n_zero_libsize = n_zero_lib,
    tot_chi        = cap$tot.chi,
    SS_env         = tr["env",   "SumOfSqs"],
    SS_depth       = tr["depth", "SumOfSqs"],
    F_env          = tr["env",   "F"],
    F_depth        = tr["depth", "F"],
    P_env          = tr["env",   "Pr(>F)"],
    P_depth        = tr["depth", "Pr(>F)"],
    pct_env        = 100 * tr["env",   "SumOfSqs"] / cap$tot.chi,   # 02:1700
    pct_depth      = 100 * tr["depth", "SumOfSqs"] / cap$tot.chi,
    adjR2_whole    = full,
    adjR2_env      = full - no_env,
    adjR2_depth    = full - no_dep)
}

res <- imap_dfr(sets, ~ run_set(.x, .y))

cat("\n-- inertia fractions, the published metric (SumOfSqs / tot.chi) --\n")
print(as.data.frame(res %>% select(set, n_genera_used, pct_env, pct_depth,
                                   F_env, F_depth, P_env, P_depth)), digits = 4)
cat("\n-- true marginal adjusted R2, for comparison (R1 #3) --\n")
print(as.data.frame(res %>% select(set, n_genera_used, adjR2_env, adjR2_depth,
                                   adjR2_whole)), digits = 3)

cat(sprintf("\n  Set A should land near the published %.1f%% / %.1f%%.\n",
            ms_pct_env, ms_pct_depth))
cat("  If B and C land close to A, the looser genus set did not drive the\n")
cat("  result and redescribing the set is enough. If they differ materially,\n")
cat("  the ordination has to be re-run on the >= 2-sample set.\n")

delta <- res %>% mutate(d_env   = pct_env   - res$pct_env[1],
                        d_depth = pct_depth - res$pct_depth[1]) %>%
  select(set, n_genera_used, pct_env, d_env, pct_depth, d_depth)
cat("\n-- change relative to set A --\n")
print(as.data.frame(delta), digits = 3)

# =============================================================================
# 4. FIGURE
# =============================================================================
hdr("4. FIGURE")

pA <- res %>%
  select(set, n_genera_used, pct_env, pct_depth) %>%
  pivot_longer(c(pct_env, pct_depth), names_to = "term", values_to = "pct") %>%
  mutate(term = recode(term, pct_env = "Environment | core",
                             pct_depth = "Depth | core"),
         set  = factor(set, levels = names(sets)),
         ref  = if_else(term == "Environment | core", ms_pct_env, ms_pct_depth)) %>%
  ggplot(aes(fct_rev(set), pct, fill = term)) +
  geom_col(width = 0.65, alpha = 0.85) +
  geom_hline(aes(yintercept = ref), linetype = 2, colour = "grey35", linewidth = 0.4) +
  geom_text(aes(label = sprintf("%.1f%% (n=%d)", pct, n_genera_used)),
            hjust = -0.08, size = 3) +
  facet_wrap(~ term) +
  coord_flip(clip = "off") +
  scale_fill_manual(values = c(`Environment | core` = "#2C6E8F",
                               `Depth | core` = "#DFAC5A"), guide = "none") +
  expand_limits(y = max(res$pct_env) * 1.35) +
  labs(x = NULL, y = "Constrained inertia as % of total (published metric)",
       title = "R1 #2: does the genus-set definition change the dbRDA?",
       subtitle = "dashed line = the value printed in Table S11A") +
  theme_q2
ggsave(file.path(out_fig, "pQ2_genus_set_comparison.svg"), pA, width = 8, height = 4)
ggsave(file.path(out_fig, "pQ2_genus_set_comparison.png"), pA, width = 8, height = 4, dpi = 300)
cat("    wrote: pQ2_genus_set_comparison.{svg,png}\n")

# =============================================================================
# 5. RECORDS
# =============================================================================
hdr("5. WRITE")

write_tsv(res,        file.path(out_tab, "DIAG_q2_genus_set_comparison_as_used.tsv"))
write_tsv(membership, file.path(out_tab, "DIAG_q2_genus_set_membership_as_used.tsv"))
write_tsv(delta,      file.path(out_tab, "DIAG_q2_genus_set_delta_as_used.tsv"))
write_tsv(n_pass_tbl, file.path(out_tab, "DIAG_q2_s10_n_pass_per_genus_as_used.tsv"))
write_tsv(tibble(kitome_genus = kitome_genera,
                 in_set_A = kitome_genera %in% sets[[1]]),
          file.path(out_tab, "DIAG_q2_kitome_genera_as_used.tsv"))

cat("  5 tables ->", out_tab, "\n")
cat("  1 figure ->", out_fig, "\n")
cat("\n=== 07_revision_q2_genus_set.R complete ===\n")
