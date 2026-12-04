# =============================================================================
# 11_revision_q3_entry_order.R
#
# PURPOSE
#   Reviewer 1 #3. The paper reports environment 13.7% and depth 9.6% of total
#   inertia, labelled "marginal adjusted R2". They are neither marginal nor
#   adjusted R2: they are sequential (Type I) sums of squares from
#   anova(cap_p, by = "terms"), divided by cap_p$tot.chi, with ENVIRONMENT
#   ENTERED FIRST. True marginal adjusted R2 gives 8.07% / 8.61% - and the
#   ranking of the two terms reverses.
#
#   This script measures whether entry order alone accounts for that reversal,
#   by refitting each of the four published models with DEPTH entered first and
#   nothing else changed.
#
# WHAT IT ANSWERS
#   If entry order is the whole story, then swapping the order moves the large
#   shared component from environment onto depth, and the shared component is
#   the same number measured from either side.
#
# REQUIRES - run AFTER 099_community_testing_all_revision.R, in the same
#   session. These objects must already be in memory:
#     D_bc,     meta_mod   ... community, 158 genera
#     D_bc_auth, meta_auth ... damage-authenticated genera
#     D_bc_mag, meta       ... MAG, 23
#     D_bc_ko,  meta_ko    ... KO
#   Column names differ between tiers; they are set in the EDIT HERE block.
#
# OUTPUT
#   DIAG_q3_entry_order_as_used.tsv   one row per tier per term per order
#   DIAG_q3_entry_order_summary_as_used.tsv   one row per tier, wide
# =============================================================================

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(readr)
  library(vegan); library(permute)
})

# =============================================================================
# EDIT HERE - every path, threshold and setting used below is set in this block
# =============================================================================

rev_dir   <- path.expand("revision_analyses")
out_tab   <- file.path(rev_dir, "ouput_marginal")

n_perm    <- 9999        # as published. Lowering it speeds the run but makes the
                         # P values coarser; 9999 is what the paper reports.
seed_perm <- 42          # as published. Changing it moves P values in the 4th
                         # decimal only; it does NOT move the SS apportionment,
                         # which is deterministic.
sqrt_dist <- TRUE        # as published in every capscale() call in 099.
                         # Changing it changes the model, not just the test.

## Which tiers to run, and where each one's env / depth / site vectors come
## from. Dropping a tier from this list only shortens the output table.
tiers <- list(
  Community_158 = list(D = "D_bc",      data = "meta_mod",
                       env = "meta_mod$EnvironmentCombined",
                       dep = "meta_mod$depth_mid_cm",
                       sit = "meta_mod$Site_clean"),
  Auth          = list(D = "D_bc_auth", data = "meta_auth",
                       env = "meta_mod$EnvironmentCombined",
                       dep = "meta_mod$depth_mid_cm",
                       sit = "meta_mod$Site_clean"),
  MAG_23        = list(D = "D_bc_mag",  data = "meta",
                       env = "meta$environment",
                       dep = "meta$depth_cm",
                       sit = "meta$site"),
  KO            = list(D = "D_bc_ko",   data = "meta_ko",
                       env = "meta_ko$environment",
                       dep = "meta_ko$depth_cm",
                       sit = "meta_ko$site")
)

# =============================================================================
# 1. Guards
# =============================================================================

if (!dir.exists(out_tab)) stop("Output dir does not exist: ", out_tab)

for (tn in names(tiers)) {
  for (ob in c(tiers[[tn]]$D, tiers[[tn]]$data)) {
    if (!exists(ob)) stop("Object '", ob, "' not in memory (tier ", tn,
                          "). Run 099_community_testing_all_revision.R first.")
  }
}

## The auth tier mixes meta_mod vectors with data = meta_auth. Only valid if
## the sample vectors agree - otherwise the rows are misaligned and silently so.
if (exists("meta_mod") && exists("meta_auth")) {
  if (!identical(meta_mod$sample, meta_auth$sample))
    stop("meta_mod$sample != meta_auth$sample - the Auth tier would be misaligned.")
}

cat("=== 11_revision_q3_entry_order.R ===\n")
cat(sprintf("Settings actually used: n_perm = %d, seed = %d, sqrt.dist = %s\n",
            n_perm, seed_perm, sqrt_dist))
cat(sprintf("Tiers: %s\n", paste(names(tiers), collapse = ", ")))
cat(sprintf("Writing to: %s\n\n", out_tab))

# =============================================================================
# 2. Helper - sequential term table for ONE model in ONE entry order
# =============================================================================

## Builds a clean 3-column frame so the formula can never pick up a same-named
## column from the tier's own metadata.
seq_terms_one <- function(D, env, dep, sit, first = c("env", "depth")) {
  first <- match.arg(first)
  Dd    <- as.dist(D)
  dd    <- data.frame(env   = env,
                      depth = dep,
                      site  = sit,
                      stringsAsFactors = FALSE)
  fml   <- if (first == "env") {
    Dd ~ env + depth + Condition(site)
  } else {
    Dd ~ depth + env + Condition(site)
  }
  set.seed(seed_perm)
  cap <- capscale(fml, data = dd, sqrt.dist = sqrt_dist)
  set.seed(seed_perm)
  tt  <- anova(cap, by = "terms", permutations = n_perm)

  tibble(term    = rownames(tt),
         df      = tt[["Df"]],
         ss      = tt[["SumOfSqs"]],
         f_stat  = tt[["F"]],
         p_perm  = tt[[grep("^Pr", colnames(tt))[1]]],
         tot_chi = cap$tot.chi) %>%
    filter(term %in% c("env", "depth")) %>%
    mutate(entered_first = first,
           frac_tot      = ss / tot_chi)
}

# =============================================================================
# 3. Run every tier in both orders
# =============================================================================

res_long <- bind_rows(lapply(names(tiers), function(tn) {
  tc  <- tiers[[tn]]
  D   <- get(tc$D)
  env <- eval(parse(text = tc$env))
  dep <- eval(parse(text = tc$dep))
  sit <- eval(parse(text = tc$sit))

  cat(sprintf("-- %s (n = %d) --\n", tn, length(dep)))

  bind_rows(
    seq_terms_one(D, env, dep, sit, first = "env"),
    seq_terms_one(D, env, dep, sit, first = "depth")
  ) %>% mutate(tier = tn, .before = 1)
}))

# =============================================================================
# 4. Shared component, and the two self-checks
# =============================================================================

wide <- res_long %>%
  select(tier, term, entered_first, ss, frac_tot, f_stat, p_perm, tot_chi) %>%
  pivot_wider(names_from  = entered_first,
              values_from = c(ss, frac_tot, f_stat, p_perm),
              names_sep   = "_")

## Total constrained SS must be invariant to order (acceptance criterion 1)
tot_check <- res_long %>%
  group_by(tier, entered_first) %>%
  summarise(tot_constrained_ss = sum(ss), .groups = "drop") %>%
  pivot_wider(names_from = entered_first, values_from = tot_constrained_ss) %>%
  mutate(abs_diff = abs(env - depth))

## Shared SS, measured from each side (acceptance criterion 2)
shared <- wide %>%
  mutate(ss_when_first  = if_else(term == "env", ss_env,   ss_depth),
         ss_when_second = if_else(term == "env", ss_depth, ss_env),
         shared_ss      = ss_when_first - ss_when_second) %>%
  select(tier, term, ss_when_first, ss_when_second, shared_ss)

shared_cons <- shared %>%
  group_by(tier) %>%
  summarise(shared_env_side   = shared_ss[term == "env"],
            shared_depth_side = shared_ss[term == "depth"],
            abs_diff          = abs(shared_env_side - shared_depth_side),
            .groups = "drop")

summary_tbl <- wide %>%
  left_join(shared %>% select(tier, term, shared_ss), by = c("tier", "term")) %>%
  mutate(pct_when_first  = 100 * if_else(term == "env", frac_tot_env,   frac_tot_depth),
         pct_when_second = 100 * if_else(term == "env", frac_tot_depth, frac_tot_env),
         pct_shared      = 100 * shared_ss / tot_chi) %>%
  select(tier, term, pct_when_first, pct_when_second, pct_shared,
         f_stat_env, f_stat_depth, p_perm_env, p_perm_depth, tot_chi)

cat("\n=== Sequential % of total inertia, by entry order ===\n")
print(as.data.frame(summary_tbl %>%
        select(tier, term, pct_when_first, pct_when_second, pct_shared)),
      digits = 4)

cat("\n=== ACCEPTANCE 1: total constrained SS invariant to order ===\n")
print(as.data.frame(tot_check), digits = 8)
cat(sprintf("max_abs_diff_totSS = %.3e  (must be ~0)\n", max(tot_check$abs_diff)))

cat("\n=== ACCEPTANCE 2: shared SS agrees from both sides ===\n")
print(as.data.frame(shared_cons), digits = 8)
cat(sprintf("shared_consistency max_abs_diff = %.3e  (must be ~0)\n",
            max(shared_cons$abs_diff)))

cat("\n=== Significance under both orders (does order change the verdict?) ===\n")
print(as.data.frame(res_long %>%
        select(tier, term, entered_first, f_stat, p_perm)), digits = 4)

# =============================================================================
# 5. Write
# =============================================================================

f_long <- file.path(out_tab, "DIAG_q3_entry_order_as_used.tsv")
f_wide <- file.path(out_tab, "DIAG_q3_entry_order_summary_as_used.tsv")

write_tsv(res_long,    f_long)
write_tsv(summary_tbl, f_wide)

cat(sprintf("\nWritten: %s\nWritten: %s\n", f_long, f_wide))
cat("Reminder: nothing here is a result until the two acceptance lines read ~0.\n")
