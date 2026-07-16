# =============================================================================
# 099_STATISTICAL_FRAGILITY_AUDIT_v3_COMM099locked.R
# Reviewer-facing sensitivity checks for Jossavannet sedaDNA analyses
#
# IMPORTANT DESIGN DECISION
#   The primary community tests in this script are locked to
#   099_community_testing_all.R:
#     - Bray-Curtis on relative abundance
#     - capscale(D_bc ~ EnvironmentCombined + depth_mid_cm + Condition(Site_clean),
#                sqrt.dist = TRUE)
#     - anova(..., permutations = 9999) for the primary dbRDA table
#     - Transient-only adonis2(..., by = "margin")
#     - explicit within-site Mantel permutation loop
#     - centroid succession from the same Bray-Curtis matrix
#
#   The site-blocked dbRDA and PERMDISP outputs are additional reviewer audits.
#   They are written separately and should not overwrite the primary Scomm/S10/S15
#   style tables.
#
#   No CLR/Aitchison. No Jaccard. No Hellinger/Euclidean sensitivity.
# =============================================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(vegan)
  library(permute)
})

# =============================================================================
# 0. Paths - edit this block only
# =============================================================================
base_dir <- normalizePath("/Users/tubartol/Documents/UiO/Stickelbacks", mustWork = TRUE)

out_fig  <- file.path(base_dir, "manuscript_final/figures/stat_fragility")
out_tab  <- file.path(base_dir, "manuscript_final/tabels/stat_fragility")
out_rds  <- file.path(base_dir, "manuscript_final/dataframes")
snap_dir <- file.path(base_dir, "manuscript_final/snapshots")
my_tab   <- file.path(base_dir, "manuscript_final/my_tabels")

dir.create(out_fig, recursive = TRUE, showWarnings = FALSE)
dir.create(out_tab, recursive = TRUE, showWarnings = FALSE)

# Required community inputs
f_prok_long <- file.path(out_rds, "prok_genus_ECO_STRICT_long.rds")
f_meta      <- file.path(my_tab, "meta_ord37_clean.csv")
f_qc_snap   <- file.path(snap_dir, "QC_session_snapshot.rds")

# Optional authenticated-genus inputs.
# Preferred: your separate RDS files, as in your current workflow.
f_auth_xrel   <- file.path(out_rds, "prok_genus_x_rel_auth.rds")
f_auth_xcount <- file.path(out_rds, "prok_genus_x_counts_auth.rds")
f_auth_genera <- file.path(out_rds, "prok_auth_genera_in_X.rds")

# Optional MAG / KO inputs
f_mag <- file.path(my_tab, "MAG_backmap_abundance_matrix_RPM.rds")
f_ko  <- file.path(my_tab, "KO_sample_matrix.rds")
f_meta_MAG  <- file.path(my_tab, "MAG_meta.rds")

# =============================================================================
# 1. Shared settings and helpers
# =============================================================================
set.seed(42)
n_perm <- 9999

env_order  <- c("Marine", "Transient", "Freshwater")
site_order <- c("J1", "J3", "J4")
cols_site  <- c(J1 = "#E69F00", J3 = "#009E73", J4 = "#CC79A7")

need_cols <- function(df, cols, label = deparse(substitute(df))) {
  miss <- setdiff(cols, names(df))
  if (length(miss) > 0) {
    stop(label, " is missing columns: ", paste(miss, collapse = ", "))
  }
  invisible(TRUE)
}

make_rel <- function(X) {
  X <- as.matrix(X)
  storage.mode(X) <- "numeric"
  rs <- rowSums(X, na.rm = TRUE)
  if (any(rs <= 0)) {
    message("Dropping ", sum(rs <= 0), " zero-sum samples before relative-abundance conversion.")
    X <- X[rs > 0, , drop = FALSE]
    rs <- rowSums(X, na.rm = TRUE)
  }
  sweep(X, 1, rs, "/")
}

perm_pvals <- function(perm_r, obs_r) {
  c(
    p_two_sided = mean(abs(perm_r) >= abs(obs_r), na.rm = TRUE),
    p_one_sided = (sum(perm_r >= obs_r, na.rm = TRUE) + 1) / (length(perm_r) + 1)
  )
}

safe_cor <- function(x, y) {
  ok <- is.finite(x) & is.finite(y)
  if (sum(ok) < 3) return(NA_real_)
  suppressWarnings(cor(x[ok], y[ok], method = "spearman"))
}

safe_cor_p <- function(x, y) {
  ok <- is.finite(x) & is.finite(y)
  if (sum(ok) < 3) return(NA_real_)
  suppressWarnings(cor.test(x[ok], y[ok], method = "spearman", exact = FALSE)$p.value)
}

make_genus_matrix <- function(long_df, meta_df) {
  need_cols(long_df, c("sample", "taxon", "reads"), "long_df")
  need_cols(meta_df, c("sample", "EnvironmentCombined", "Site_clean", "depth_mid_cm"), "meta_df")

  X_counts <- long_df %>%
    filter(sample %in% meta_df$sample) %>%
    select(sample, taxon, reads) %>%
    group_by(sample, taxon) %>%
    summarise(reads = sum(reads, na.rm = TRUE), .groups = "drop") %>%
    pivot_wider(names_from = taxon, values_from = reads, values_fill = 0) %>%
    as.data.frame()

  rownames(X_counts) <- X_counts$sample
  X_counts$sample <- NULL
  X_counts <- as.matrix(X_counts)

  meta_use <- meta_df %>%
    filter(sample %in% rownames(X_counts)) %>%
    distinct(sample, .keep_all = TRUE) %>%
    arrange(match(sample, rownames(X_counts)))

  X_counts <- X_counts[meta_use$sample, , drop = FALSE]
  stopifnot(identical(rownames(X_counts), meta_use$sample))

  list(X_counts = X_counts, X_rel = make_rel(X_counts), meta = meta_use)
}

normalise_meta_comm <- function(meta_df) {
  meta_df %>%
    filter(EnvironmentCombined %in% env_order, Site_clean %in% site_order) %>%
    mutate(
      sample = as.character(sample),
      EnvironmentCombined = factor(EnvironmentCombined, levels = env_order),
      Site_clean = factor(Site_clean, levels = site_order),
      depth_mid_cm = as.numeric(depth_mid_cm)
    ) %>%
    filter(!is.na(EnvironmentCombined), !is.na(Site_clean), is.finite(depth_mid_cm)) %>%
    distinct(sample, .keep_all = TRUE)
}

# =============================================================================
# 2. EXACT 099-style layer test
# =============================================================================
# This is deliberately close to 099_community_testing_all.R.
# For non-community layers, the wrapper renames columns to these names first.
# =============================================================================
run_099_style_layer <- function(X_rel, meta_mod, layer_name,
                                sample_col = "sample",
                                env_col = "EnvironmentCombined",
                                site_col = "Site_clean",
                                depth_col = "depth_mid_cm",
                                prefix = NULL) {
  if (is.null(prefix)) prefix <- layer_name

  need_cols(meta_mod, c(sample_col, env_col, site_col, depth_col), "meta_mod")

  # Convert metadata to the same names used in 099_community_testing_all.R.
  meta_099 <- meta_mod %>%
    transmute(
      sample = as.character(.data[[sample_col]]),
      EnvironmentCombined = factor(.data[[env_col]], levels = env_order),
      Site_clean = factor(.data[[site_col]], levels = site_order),
      depth_mid_cm = as.numeric(.data[[depth_col]])
    ) %>%
    filter(!is.na(EnvironmentCombined), !is.na(Site_clean), is.finite(depth_mid_cm)) %>%
    distinct(sample, .keep_all = TRUE)

  X_rel <- as.matrix(X_rel)
  storage.mode(X_rel) <- "numeric"
  common <- intersect(rownames(X_rel), meta_099$sample)
  if (length(common) < 8) stop(layer_name, ": fewer than 8 shared samples.")

  meta_099 <- meta_099 %>%
    filter(sample %in% common) %>%
    arrange(match(sample, rownames(X_rel)))
  X_rel <- X_rel[meta_099$sample, , drop = FALSE]
  X_rel <- make_rel(X_rel)
  meta_099 <- meta_099[match(rownames(X_rel), meta_099$sample), ]
  stopifnot(identical(rownames(X_rel), meta_099$sample))

  cat("\n============================================================\n")
  cat("Layer:", layer_name, "\n")
  cat("============================================================\n")

  # ---- Balance diagnostics --------------------------------------------------
  balance_env_site <- meta_099 %>%
    count(Site_clean, EnvironmentCombined, name = "n") %>%
    arrange(Site_clean, EnvironmentCombined)
  write_csv(balance_env_site,
            file.path(out_tab, paste0(prefix, "_00_balance_env_site.csv")))

  trans_depth_range <- meta_099 %>%
    filter(EnvironmentCombined == "Transient") %>%
    group_by(Site_clean) %>%
    summarise(
      n = n(),
      depth_min = min(depth_mid_cm, na.rm = TRUE),
      depth_max = max(depth_mid_cm, na.rm = TRUE),
      depth_span = depth_max - depth_min,
      .groups = "drop"
    )
  write_csv(trans_depth_range,
            file.path(out_tab, paste0(prefix, "_00_transient_depth_ranges.csv")))

  cat("\nSample balance: environment x site\n")
  print(balance_env_site)
  cat("\nTransient depth ranges by site\n")
  print(trans_depth_range)

  # ---- Distance matrix ------------------------------------------------------
  bc_full <- as.matrix(vegdist(X_rel, method = "bray"))
  D_bc <- vegdist(X_rel, method = "bray")
  stopifnot(identical(labels(D_bc), meta_099$sample))

  # ---- (a) Primary dbRDA: EXACT 099-style free permutations -----------------
  set.seed(42)
  cap_p <- capscale(
    D_bc ~ EnvironmentCombined + depth_mid_cm + Condition(Site_clean),
    data = meta_099,
    sqrt.dist = TRUE
  )
  cap_overall <- anova(cap_p, permutations = n_perm)
  cap_terms   <- anova(cap_p, by = "terms", permutations = n_perm)
  cap_axis    <- anova(cap_p, by = "axis",  permutations = n_perm)

  r2_env   <- cap_terms["EnvironmentCombined", "SumOfSqs"] / cap_p$tot.chi
  r2_depth <- cap_terms["depth_mid_cm", "SumOfSqs"] / cap_p$tot.chi

  cat("\n== 099-style partial dbRDA (primary; free permutations) ==\n")
  print(cap_terms)
  cat(sprintf("Environment R2: %.3f (%.1f%%)\nDepth       R2: %.3f (%.1f%%)\n",
              r2_env, r2_env * 100, r2_depth, r2_depth * 100))

  write_csv(as.data.frame(cap_overall) %>% rownames_to_column("term"),
            file.path(out_tab, paste0(prefix, "_Scomm_a_dbRDA_overall_EXACT099.csv")))
  write_csv(as.data.frame(cap_terms) %>% rownames_to_column("term"),
            file.path(out_tab, paste0(prefix, "_Scomm_a_dbRDA_terms_EXACT099.csv")))
  write_csv(as.data.frame(cap_axis) %>% rownames_to_column("axis"),
            file.path(out_tab, paste0(prefix, "_Scomm_a_dbRDA_axis_EXACT099.csv")))

  cap_primary_out <- as.data.frame(cap_terms) %>%
    rownames_to_column("term") %>%
    mutate(
      layer = layer_name,
      R2_total = SumOfSqs / cap_p$tot.chi,
      permutation = "free permutations = 9999, as in 099_community_testing_all.R",
      model = "capscale(Bray-Curtis ~ EnvironmentCombined + depth_mid_cm + Condition(Site_clean), sqrt.dist = TRUE)"
    )

  # ---- (a2) Reviewer sensitivity: same model but site-blocked permutations ---
  h_site <- permute::how(nperm = n_perm, blocks = meta_099$Site_clean)
  cap_terms_blocked <- anova(cap_p, by = "terms", permutations = h_site)
  cap_blocked_out <- as.data.frame(cap_terms_blocked) %>%
    rownames_to_column("term") %>%
    mutate(
      layer = layer_name,
      R2_total = SumOfSqs / cap_p$tot.chi,
      permutation = "permute::how(nperm = 9999, blocks = Site_clean)",
      model = "same capscale model; reviewer sensitivity only"
    )
  write_csv(cap_blocked_out,
            file.path(out_tab, paste0(prefix, "_Scomm_a_dbRDA_terms_siteBlocked_REVIEWER.csv")))

  cat("\n== Reviewer sensitivity: same dbRDA, site-blocked permutations ==\n")
  print(cap_terms_blocked)

  # ---- (b) Transient PERMANOVA: EXACT 099-style -----------------------------
  trans_meta <- meta_099 %>% filter(EnvironmentCombined == "Transient")
  perm_trans <- NULL
  if (nrow(trans_meta) >= 8 && n_distinct(trans_meta$Site_clean) >= 2) {
    set.seed(42)
    perm_trans <- adonis2(
      vegdist(X_rel[trans_meta$sample, , drop = FALSE], method = "bray") ~
        depth_mid_cm + Site_clean,
      data = trans_meta,
      permutations = n_perm,
      by = "margin"
    )
    cat("\n== 099-style Transient PERMANOVA, by = margin ==\n")
    print(perm_trans)
    write_csv(as.data.frame(perm_trans) %>% rownames_to_column("term"),
              file.path(out_tab, paste0(prefix, "_Scomm_b_PERMANOVA_Transient_EXACT099.csv")))
  }

  # ---- (c) Within-site stratified Mantel: explicit loop ---------------------
  sites_vec <- unique(trans_meta$Site_clean)
  within_site_pairs <- do.call(rbind, lapply(sites_vec, function(s) {
    samp_s <- trans_meta$sample[trans_meta$Site_clean == s]
    if (length(samp_s) < 2) return(NULL)
    idx <- combn(seq_along(samp_s), 2)
    s1 <- samp_s[idx[1, ]]; s2 <- samp_s[idx[2, ]]
    data.frame(
      site = as.character(s),
      s1 = s1,
      s2 = s2,
      bc_dist = mapply(function(a, b) bc_full[a, b], s1, s2),
      depth_dist = abs(trans_meta$depth_mid_cm[match(s1, trans_meta$sample)] -
                         trans_meta$depth_mid_cm[match(s2, trans_meta$sample)]),
      stringsAsFactors = FALSE
    )
  }))

  mantel_out <- NULL
  site_cors <- NULL
  dist_corrected <- NULL
  corrected_site_cor <- NULL

  if (!is.null(within_site_pairs) && nrow(within_site_pairs) >= 3) {
    cat(sprintf("\n== 099-style within-site pairs: %d ==\n", nrow(within_site_pairs)))
    print(within_site_pairs %>% count(site))

    obs_r <- cor(within_site_pairs$depth_dist, within_site_pairs$bc_dist, method = "spearman")

    set.seed(42)
    perm_r <- numeric(n_perm)
    for (i in seq_len(n_perm)) {
      shuf <- within_site_pairs$depth_dist
      for (s in unique(within_site_pairs$site)) {
        idx_s <- which(within_site_pairs$site == s)
        shuf[idx_s] <- sample(shuf[idx_s])
      }
      perm_r[i] <- cor(shuf, within_site_pairs$bc_dist, method = "spearman")
    }
    pv <- perm_pvals(perm_r, obs_r)

    mantel_out <- tibble(
      layer = layer_name,
      test = "within_site_stratified_mantel",
      r = obs_r,
      p_two_sided = pv["p_two_sided"],
      p_one_sided = pv["p_one_sided"],
      permutations = n_perm,
      n_pairs = nrow(within_site_pairs),
      note = "depth permuted within site blocks; BC on relative abundance"
    )

    cat(sprintf("Observed Spearman r: %.4f\n  p (two-sided)= %.4f\n  p (one-sided +1)= %.4f\n",
                obs_r, pv["p_two_sided"], pv["p_one_sided"]))

    site_cors <- within_site_pairs %>%
      group_by(site) %>%
      summarise(
        n_pairs = n(),
        r_spearman = safe_cor(depth_dist, bc_dist),
        p_value = safe_cor_p(depth_dist, bc_dist),
        .groups = "drop"
      )

    write_csv(mantel_out,
              file.path(out_tab, paste0(prefix, "_Scomm_c_Mantel_withinSite_stratified_EXACT099.csv")))
    write_csv(within_site_pairs,
              file.path(out_tab, paste0(prefix, "_Scomm_c_Mantel_withinSite_pairs_EXACT099.csv")))
    write_csv(site_cors,
              file.path(out_tab, paste0(prefix, "_Scomm_d_Mantel_withinSite_perSite_EXACT099.csv")))
  }

  # ---- (e) Centroid succession: EXACT 099-style -----------------------------
  get_refs <- function(env_label, site_val) {
    meta_099$sample[meta_099$EnvironmentCombined == env_label &
                      meta_099$Site_clean == site_val]
  }

  dist_corrected <- lapply(seq_len(nrow(trans_meta)), function(i) {
    s <- trans_meta$sample[i]
    site <- as.character(trans_meta$Site_clean[i])
    rm <- get_refs("Marine", site)
    rf <- get_refs("Freshwater", site)
    d_mar <- if (length(rm)) mean(bc_full[s, rm]) else NA_real_
    d_fw <- if (length(rf)) mean(bc_full[s, rf]) else NA_real_
    mar_frac <- if (!is.na(d_mar) && !is.na(d_fw)) {
      (1 - d_mar) / ((1 - d_mar) + (1 - d_fw))
    } else NA_real_
    data.frame(
      sample = s,
      Site_clean = site,
      depth_mid_cm = trans_meta$depth_mid_cm[i],
      mean_bc_marine = round(d_mar, 3),
      mean_bc_fresh = round(d_fw, 3),
      marine_fraction = round(mar_frac, 3),
      has_marine_ref = !is.na(d_mar)
    )
  }) %>% bind_rows()

  corrected_site_cor <- dist_corrected %>%
    filter(has_marine_ref) %>%
    group_by(Site_clean) %>%
    summarise(
      n = n(),
      rho_mar_frac = suppressWarnings(cor(marine_fraction, depth_mid_cm,
                                          method = "spearman", use = "complete.obs")),
      p_mar_frac = suppressWarnings(cor.test(marine_fraction, depth_mid_cm,
                                             method = "spearman", exact = FALSE)$p.value),
      rho_fresh = suppressWarnings(cor(mean_bc_fresh, depth_mid_cm,
                                       method = "spearman", use = "complete.obs")),
      p_fresh = suppressWarnings(cor.test(mean_bc_fresh, depth_mid_cm,
                                          method = "spearman", exact = FALSE)$p.value),
      .groups = "drop"
    )

  cat("\n== 099-style centroid succession (within-site) ==\n")
  print(as.data.frame(corrected_site_cor))

  j1_df <- dist_corrected %>% filter(Site_clean == "J1")
  ct_j1 <- if (nrow(j1_df) >= 3) {
    suppressWarnings(cor.test(j1_df$mean_bc_fresh, j1_df$depth_mid_cm,
                              method = "spearman", exact = FALSE))
  } else NULL
  if (!is.null(ct_j1)) {
    cat(sprintf("J1 FW dist vs depth: rho=%.3f, p=%.4f (n=%d)\n",
                ct_j1$estimate, ct_j1$p.value, nrow(j1_df)))
  }

  write_csv(dist_corrected,
            file.path(out_tab, paste0(prefix, "_Scomm_e_DistToCentroids_EXACT099.csv")))
  write_csv(corrected_site_cor,
            file.path(out_tab, paste0(prefix, "_Scomm_e_CentroidCorrelation_withinSite_EXACT099.csv")))

  # ---- Return all objects used by reviewer audit blocks ---------------------
  list(
    layer = layer_name,
    X_rel = X_rel,
    meta_099 = meta_099,
    D_bc = D_bc,
    bc_full = bc_full,
    cap_primary = cap_primary_out,
    cap_blocked = cap_blocked_out,
    perm_trans = perm_trans,
    mantel = mantel_out,
    site_cors = site_cors,
    dist_corrected = dist_corrected,
    corrected_site_cor = corrected_site_cor
  )
}

# =============================================================================
# 3. Reviewer audit additions: dispersion, site removal, risk groups, read depth
# =============================================================================
run_reviewer_audits <- function(res, prefix = res$layer, qc_manifest = NULL) {
  layer_name <- res$layer
  X_rel <- res$X_rel
  meta <- res$meta_099
  D_bc <- res$D_bc
  bc_full <- res$bc_full

  # ---- PERMDISP / betadisper ------------------------------------------------
  disp_env <- betadisper(D_bc, group = meta$EnvironmentCombined, type = "median")
  disp_site <- betadisper(D_bc, group = meta$Site_clean, type = "median")
  disp_env_perm <- permutest(disp_env, permutations = n_perm)
  disp_site_perm <- permutest(disp_site, permutations = n_perm)

  disp_summary <- bind_rows(
    tibble(layer = layer_name,
           grouping = "environment_global",
           F = disp_env_perm$tab[1, "F"],
           p = disp_env_perm$tab[1, "Pr(>F)"],
           note = "PERMDISP / betadisper on Bray-Curtis distances"),
    tibble(layer = layer_name,
           grouping = "site_global",
           F = disp_site_perm$tab[1, "F"],
           p = disp_site_perm$tab[1, "Pr(>F)"],
           note = "PERMDISP / betadisper on Bray-Curtis distances")
  )

  disp_within_site <- lapply(levels(meta$Site_clean), function(s) {
    m <- meta %>% filter(Site_clean == s)
    tab <- table(m$EnvironmentCombined)
    ok_env <- names(tab)[tab >= 2]
    if (length(ok_env) < 2) return(NULL)
    m <- m %>% filter(EnvironmentCombined %in% ok_env)
    D_s <- vegdist(X_rel[m$sample, , drop = FALSE], method = "bray")
    bd <- betadisper(D_s, group = droplevels(m$EnvironmentCombined), type = "median")
    pt <- permutest(bd, permutations = n_perm)
    tibble(layer = layer_name,
           grouping = paste0("environment_within_", s),
           F = pt$tab[1, "F"],
           p = pt$tab[1, "Pr(>F)"],
           note = "Within-site PERMDISP; only sites with >=2 samples per env tested")
  }) %>% bind_rows()

  disp_summary <- bind_rows(disp_summary, disp_within_site)
  write_csv(disp_summary, file.path(out_tab, paste0(prefix, "_03_betadisper_REVIEWER.csv")))
  cat("\nDispersion checks\n")
  print(disp_summary)

  dist_cent_env <- tibble(
    sample = meta$sample,
    EnvironmentCombined = meta$EnvironmentCombined,
    Site_clean = meta$Site_clean,
    depth_mid_cm = meta$depth_mid_cm,
    dist_to_env_median = disp_env$distances,
    dist_to_site_median = disp_site$distances
  )
  write_csv(dist_cent_env, file.path(out_tab, paste0(prefix, "_03_distance_to_group_median_REVIEWER.csv")))

  # ---- Site-removal sensitivity --------------------------------------------
  site_sens <- lapply(levels(meta$Site_clean), function(drop_site) {
    m <- meta %>% filter(Site_clean != drop_site)
    if (nrow(m) < 10 || n_distinct(m$EnvironmentCombined) < 2 || n_distinct(m$Site_clean) < 2) {
      return(NULL)
    }
    D <- vegdist(X_rel[m$sample, , drop = FALSE], method = "bray")
    h <- permute::how(nperm = n_perm, blocks = droplevels(m$Site_clean))
    cap <- capscale(D ~ EnvironmentCombined + depth_mid_cm + Condition(Site_clean),
                    data = m, sqrt.dist = TRUE)
    a <- anova(cap, by = "terms", permutations = h)
    tibble(
      layer = layer_name,
      sensitivity = paste0("drop_site_", drop_site),
      n = nrow(m),
      env_R2 = a["EnvironmentCombined", "SumOfSqs"] / cap$tot.chi,
      env_p = a["EnvironmentCombined", "Pr(>F)"],
      depth_R2 = a["depth_mid_cm", "SumOfSqs"] / cap$tot.chi,
      depth_p = a["depth_mid_cm", "Pr(>F)"],
      note = "reviewer sensitivity; site-blocked permutations"
    )
  }) %>% bind_rows()

  risky_groups <- list(
    no_J4_Transient = meta %>% filter(!(Site_clean == "J4" & EnvironmentCombined == "Transient")),
    no_Marine = meta %>% filter(EnvironmentCombined != "Marine"),
    Transient_only = meta %>% filter(EnvironmentCombined == "Transient")
  )

  group_sens <- lapply(names(risky_groups), function(nm) {
    m <- risky_groups[[nm]]
    if (nrow(m) < 8 || n_distinct(m$Site_clean) < 2) return(NULL)
    D <- vegdist(X_rel[m$sample, , drop = FALSE], method = "bray")
    h <- permute::how(nperm = n_perm, blocks = droplevels(m$Site_clean))

    if (n_distinct(m$EnvironmentCombined) >= 2) {
      cap <- capscale(D ~ EnvironmentCombined + depth_mid_cm + Condition(Site_clean),
                      data = m, sqrt.dist = TRUE)
      a <- anova(cap, by = "terms", permutations = h)
      tibble(
        layer = layer_name,
        sensitivity = nm,
        n = nrow(m),
        env_R2 = if ("EnvironmentCombined" %in% rownames(a)) a["EnvironmentCombined", "SumOfSqs"] / cap$tot.chi else NA_real_,
        env_p = if ("EnvironmentCombined" %in% rownames(a)) a["EnvironmentCombined", "Pr(>F)"] else NA_real_,
        depth_R2 = if ("depth_mid_cm" %in% rownames(a)) a["depth_mid_cm", "SumOfSqs"] / cap$tot.chi else NA_real_,
        depth_p = if ("depth_mid_cm" %in% rownames(a)) a["depth_mid_cm", "Pr(>F)"] else NA_real_,
        note = "reviewer sensitivity; site-blocked permutations"
      )
    } else {
      ad <- adonis2(D ~ depth_mid_cm + Site_clean, data = m, permutations = n_perm, by = "margin")
      tibble(
        layer = layer_name,
        sensitivity = nm,
        n = nrow(m),
        env_R2 = NA_real_,
        env_p = NA_real_,
        depth_R2 = ad["depth_mid_cm", "R2"],
        depth_p = ad["depth_mid_cm", "Pr(>F)"],
        note = "reviewer sensitivity; Transient-only adonis2 by margin"
      )
    }
  }) %>% bind_rows()

  sens_out <- bind_rows(site_sens, group_sens)
  write_csv(sens_out, file.path(out_tab, paste0(prefix, "_05_site_group_sensitivity_REVIEWER.csv")))

  # ---- Read-threshold sensitivity for community layer only ------------------
  if (!is.null(qc_manifest)) {
    need_cols(qc_manifest, c("sample", "reads_after_host", "no_data"), "qc_manifest")
    thresholds <- c(10000, 20000, 50000, 100000)
    read_sens <- purrr::map_dfr(thresholds, function(thr) {
      keep <- qc_manifest %>%
        filter(!no_data, reads_after_host >= thr, sample %in% meta$sample) %>%
        pull(sample)
      if (length(keep) < 10) return(NULL)
      m <- meta %>% filter(sample %in% keep)
      D <- vegdist(X_rel[m$sample, , drop = FALSE], method = "bray")
      h <- permute::how(nperm = n_perm, blocks = droplevels(m$Site_clean))
      cap <- capscale(D ~ EnvironmentCombined + depth_mid_cm + Condition(Site_clean),
                      data = m, sqrt.dist = TRUE)
      a <- anova(cap, by = "terms", permutations = h)
      tibble(
        layer = layer_name,
        reads_threshold = thr,
        n = nrow(m),
        env_R2 = a["EnvironmentCombined", "SumOfSqs"] / cap$tot.chi,
        env_p = a["EnvironmentCombined", "Pr(>F)"],
        depth_R2 = a["depth_mid_cm", "SumOfSqs"] / cap$tot.chi,
        depth_p = a["depth_mid_cm", "Pr(>F)"],
        note = "reviewer read-threshold sensitivity; site-blocked permutations"
      )
    })
    write_csv(read_sens, file.path(out_tab, paste0(prefix, "_07_readThreshold_sensitivity_REVIEWER.csv")))
  }

  list(dispersion = disp_summary, sensitivity = sens_out)
}

# =============================================================================
# 4. Main community layer: COMM_158
# =============================================================================
stopifnot(file.exists(f_prok_long), file.exists(f_meta))

prok_clean <- readRDS(f_prok_long)
meta_raw <- read.csv(f_meta, check.names = FALSE, row.names = 1) %>% normalise_meta_comm()

need_cols(prok_clean, c("sample", "taxon", "reads"), "prok_clean")
comm <- make_genus_matrix(prok_clean, meta_raw)

qc_manifest <- NULL
if (file.exists(f_qc_snap)) {
  qc_snap <- readRDS(f_qc_snap)
  if ("qc_manifest" %in% names(qc_snap)) {
    qc_manifest <- qc_snap$qc_manifest
    cat("\nQC manifest loaded from: ", f_qc_snap, "\n", sep = "")
  }
}

res_comm <- run_099_style_layer(
  X_rel = comm$X_rel,
  meta_mod = comm$meta,
  layer_name = "COMM_158",
  sample_col = "sample",
  env_col = "EnvironmentCombined",
  site_col = "Site_clean",
  depth_col = "depth_mid_cm",
  prefix = "COMM_158"
)

aud_comm <- run_reviewer_audits(res_comm, prefix = "COMM_158", qc_manifest = qc_manifest)

# =============================================================================
# 5.authenticated-genus layer
# =============================================================================
# =============================================================================
res_auth <- NULL
aud_auth <- NULL

auth_from_session <- exists("X_rel_auth", inherits = TRUE) &&
  exists("meta_mod", inherits = TRUE)

if (auth_from_session) {
  cat("\nAuthenticated-genus objects found in current R session. Running AUTH_GENUS audit from X_rel_auth + meta_mod.\n")

  X_auth <- as.matrix(get("X_rel_auth", inherits = TRUE))
  storage.mode(X_auth) <- "numeric"
  meta_auth_use <- get("meta_mod", inherits = TRUE)

  prev_auth <- colSums(X_auth > 0)
  auth_rel <- X_auth[, prev_auth >= 3, drop = FALSE]
  cat(sprintf("After prevalence filter (>=3 samples): %d genera retained\n", ncol(auth_rel)))

  res_auth <- run_099_style_layer(
    X_rel = auth_rel,
    meta_mod = meta_auth_use,
    layer_name = "AUTH_GENUS",
    sample_col = "sample",
    env_col = "EnvironmentCombined",
    site_col = "Site_clean",
    depth_col = "depth_mid_cm",
    prefix = "AUTH_GENUS"
  )
  aud_auth <- run_reviewer_audits(res_auth, prefix = "AUTH_GENUS", qc_manifest = NULL)

} else if (file.exists(f_auth_xrel) || file.exists(f_auth_xcount)) {
  cat("\nAuthenticated-genus RDS files found. Running AUTH_GENUS audit.\n")

  if (file.exists(f_auth_xrel)) {
    X_auth <- readRDS(f_auth_xrel)
  } else {
    X_auth <- make_rel(readRDS(f_auth_xcount))
  }

  if (file.exists(f_auth_genera)) {
    auth_genera_in_X <- readRDS(f_auth_genera)
    cat("Authenticated genera loaded:", length(auth_genera_in_X), "\n")
  }

  X_auth <- as.matrix(X_auth)
  storage.mode(X_auth) <- "numeric"
  prev_auth <- colSums(X_auth > 0)
  auth_rel <- X_auth[, prev_auth >= 3, drop = FALSE]
  cat(sprintf("After prevalence filter (>=3 samples): %d genera retained\n", ncol(auth_rel)))

  res_auth <- run_099_style_layer(
    X_rel = auth_rel,
    meta_mod = meta_raw,
    layer_name = "AUTH_GENUS",
    sample_col = "sample",
    env_col = "EnvironmentCombined",
    site_col = "Site_clean",
    depth_col = "depth_mid_cm",
    prefix = "AUTH_GENUS"
  )
  aud_auth <- run_reviewer_audits(res_auth, prefix = "AUTH_GENUS", qc_manifest = NULL)

} else if (file.exists(f_auth_snap)) {
  cat("\nCombined authenticated-genus snapshot found. Running AUTH_GENUS audit.\n")
  auth_snap <- readRDS(f_auth_snap)
  if (all(c("X_rel_auth", "meta_mod") %in% names(auth_snap))) {
    X_auth <- as.matrix(auth_snap$X_rel_auth)
    prev_auth <- colSums(X_auth > 0)
    auth_rel <- X_auth[, prev_auth >= 3, drop = FALSE]
    res_auth <- run_099_style_layer(
      X_rel = auth_rel,
      meta_mod = auth_snap$meta_mod,
      layer_name = "AUTH_GENUS",
      sample_col = "sample",
      env_col = "EnvironmentCombined",
      site_col = "Site_clean",
      depth_col = "depth_mid_cm",
      prefix = "AUTH_GENUS"
    )
    aud_auth <- run_reviewer_audits(res_auth, prefix = "AUTH_GENUS", qc_manifest = NULL)
  }
} else {
  cat("\nSkipping authenticated-genus layer. X_rel_auth + meta_mod are not in the current session and optional files were not found.\n")
}

# =============================================================================
# 6. Optional MAG layer
# =============================================================================
res_mag <- NULL
aud_mag <- NULL

mag_from_session <- exists("mag_mat_rpm", inherits = TRUE) &&
  exists("meta", inherits = TRUE)

if (mag_from_session) {
  cat("\nMAG objects found in current R session. Running MAG_23 audit from mag_mat_rpm + meta.\n")

  mag_mat_use <- get("mag_mat_rpm", inherits = TRUE)
  meta_mag_use <- get("meta", inherits = TRUE)

  meta_mag_use <- meta_mag_use[rownames(mag_mat_use), , drop = FALSE]
  stopifnot(identical(rownames(mag_mat_use), meta_mag_use$sample_dup))

  libsize_mag <- rowSums(mag_mat_use)
  stopifnot(all(libsize_mag > 0))
  mag_rel <- sweep(mag_mat_use, 1, libsize_mag, "/")

  res_mag <- run_099_style_layer(
    X_rel = mag_rel,
    meta_mod = meta_mag_use,
    layer_name = "MAG_23",
    sample_col = "sample_dup",
    env_col = "environment",
    site_col = "site",
    depth_col = "depth_cm",
    prefix = "MAG_23"
  )
  aud_mag <- run_reviewer_audits(res_mag, prefix = "MAG_23", qc_manifest = NULL)

} else if (file.exists(f_mag_snap)) {
  mag_snap <- readRDS(f_mag_snap)
  if (all(c("mag_mat_rpm", "meta") %in% names(mag_snap))) {
    cat("\nMAG backmap snapshot found. Running MAG_23 audit.\n")
    mag_rel <- make_rel(mag_snap$mag_mat_rpm)
    res_mag <- run_099_style_layer(
      X_rel = mag_rel,
      meta_mod = mag_snap$meta,
      layer_name = "MAG_23",
      sample_col = "sample_dup",
      env_col = "environment",
      site_col = "site",
      depth_col = "depth_cm",
      prefix = "MAG_23"
    )
    aud_mag <- run_reviewer_audits(res_mag, prefix = "MAG_23", qc_manifest = NULL)
  }
} else {
  cat("\nSkipping MAG layer. mag_mat_rpm + meta are not in the current session and optional file was not found:\n",
      f_mag_snap, "\n")
}

# =============================================================================
# 7. Optional KO layer
# =============================================================================
res_ko <- NULL
aud_ko <- NULL

ko_from_session <- exists("ko_sample_mat", inherits = TRUE) &&
  exists("meta", inherits = TRUE) &&
  exists("env_order", inherits = TRUE)

if (ko_from_session) {
  cat("\nKO objects found in current R session. Running KO_FUNCTION audit from ko_sample_mat + meta.\n")

  ko_sample_mat_use <- get("ko_sample_mat", inherits = TRUE)
  meta_ko_use       <- get("meta", inherits = TRUE)

  # This mirrors 099_community_testing_all.R:
  #   meta_ko <- meta[rownames(ko_sample_mat), ]
  #   ko_rel  <- sweep(ko_sample_mat, 1, rowSums(ko_sample_mat), "/")
  meta_ko_use <- meta_ko_use[rownames(ko_sample_mat_use), , drop = FALSE]
  stopifnot(identical(rownames(ko_sample_mat_use), meta_ko_use$sample_dup))

  libsize_ko <- rowSums(ko_sample_mat_use)
  stopifnot(all(libsize_ko > 0))
  ko_rel <- sweep(ko_sample_mat_use, 1, libsize_ko, "/")

  res_ko <- run_099_style_layer(
    X_rel = ko_rel,
    meta_mod = meta_ko_use,
    layer_name = "KO_FUNCTION",
    sample_col = "sample_dup",
    env_col = "environment",
    site_col = "site",
    depth_col = "depth_cm",
    prefix = "KO_FUNCTION"
  )
  aud_ko <- run_reviewer_audits(res_ko, prefix = "KO_FUNCTION", qc_manifest = NULL)

} else if (file.exists(f_ko_snap)) {
  ko_snap <- readRDS(f_ko_snap)
  if (all(c("ko_sample_mat", "meta") %in% names(ko_snap))) {
    cat("\nKO snapshot found. Running KO_FUNCTION audit from KO_depth_analysis_snapshot.rds.\n")

    ko_sample_mat_use <- ko_snap$ko_sample_mat
    meta_ko_use       <- ko_snap$meta
    meta_ko_use       <- meta_ko_use[rownames(ko_sample_mat_use), , drop = FALSE]
    stopifnot(identical(rownames(ko_sample_mat_use), meta_ko_use$sample_dup))

    libsize_ko <- rowSums(ko_sample_mat_use)
    stopifnot(all(libsize_ko > 0))
    ko_rel <- sweep(ko_sample_mat_use, 1, libsize_ko, "/")

    res_ko <- run_099_style_layer(
      X_rel = ko_rel,
      meta_mod = meta_ko_use,
      layer_name = "KO_FUNCTION",
      sample_col = "sample_dup",
      env_col = "environment",
      site_col = "site",
      depth_col = "depth_cm",
      prefix = "KO_FUNCTION"
    )
    aud_ko <- run_reviewer_audits(res_ko, prefix = "KO_FUNCTION", qc_manifest = NULL)
  } else {
    cat("\nSkipping KO layer. KO snapshot exists but does not contain ko_sample_mat + meta:\n", f_ko_snap, "\n")
  }

} else {
  cat("\nSkipping KO layer. ko_sample_mat + meta are not in the current session and no KO snapshot was found:\n",
      f_ko_snap, "\n")
  cat("Run 099_community_testing_all.R first, then source this audit script in the same R session, or save KO_depth_analysis_snapshot.rds.\n")
}

# =============================================================================
# 8. Combined reviewer-facing summaries
# =============================================================================
res_list <- list(res_comm, res_auth, res_mag, res_ko)
res_list <- res_list[!vapply(res_list, is.null, logical(1))]

aud_list <- list(aud_comm, aud_auth, aud_mag, aud_ko)
aud_list <- aud_list[!vapply(aud_list, is.null, logical(1))]

all_primary <- map_dfr(res_list, "cap_primary")
all_blocked <- map_dfr(res_list, "cap_blocked")
all_disp <- map_dfr(aud_list, "dispersion")
all_sens <- map_dfr(aud_list, "sensitivity")

write_csv(all_primary, file.path(out_tab, "ALL_layers_dbRDA_terms_EXACT099_primary.csv"))
write_csv(all_blocked, file.path(out_tab, "ALL_layers_dbRDA_terms_siteBlocked_REVIEWER.csv"))
write_csv(all_disp,    file.path(out_tab, "ALL_layers_betadisper_REVIEWER.csv"))
write_csv(all_sens,    file.path(out_tab, "ALL_layers_site_group_sensitivity_REVIEWER.csv"))

reviewer_flags <- all_primary %>%
  filter(term %in% c("EnvironmentCombined", "depth_mid_cm")) %>%
  select(layer, term, R2_total, p_primary = `Pr(>F)`) %>%
  left_join(
    all_blocked %>%
      filter(term %in% c("EnvironmentCombined", "depth_mid_cm")) %>%
      select(layer, term, p_site_blocked = `Pr(>F)`),
    by = c("layer", "term")
  ) %>%
  left_join(
    all_disp %>%
      filter(grouping == "environment_global") %>%
      select(layer, dispersion_env_p = p),
    by = "layer"
  ) %>%
  mutate(
    interpretation_flag = case_when(
      term == "EnvironmentCombined" & p_primary < 0.05 & !is.na(dispersion_env_p) & dispersion_env_p < 0.05 ~
        "primary location signal, but dispersion differs; report PERMDISP and interpret cautiously",
      p_primary < 0.05 & !is.na(p_site_blocked) & p_site_blocked >= 0.05 ~
        "primary significant, but not under site-blocked sensitivity",
      p_primary < 0.05 ~
        "primary significant under 099-style test",
      TRUE ~ "not significant under 099-style primary test"
    )
  )

write_csv(reviewer_flags, file.path(out_tab, "ALL_layers_reviewer_flags.csv"))
print(reviewer_flags)

# =============================================================================
# 9. Snapshot
# =============================================================================
saveRDS(
  list(
    created = Sys.time(),
    session_info = sessionInfo(),
    out_tab = out_tab,
    out_fig = out_fig,
    reviewer_flags = reviewer_flags,
    note = "Primary tests are 099_community_testing_all.R style; site-blocked and PERMDISP are reviewer audits."
  ),
  file.path(out_tab, "statistical_fragility_audit_snapshot.rds")
)


# =============================================================================
# Build Supplementary Table S24 from statistical-fragility audit outputs
# =============================================================================

base_dir <- normalizePath("/Users/tubartol/Documents/UiO/Stickelbacks", mustWork = TRUE)

out_tab <- file.path(base_dir, "manuscript_final/tabels/stat_fragility")

s24_file <- file.path(
  base_dir,
  "manuscript_final/tabels",
  "Supplementary_Table_S24_statistical_sensitivity.xlsx"
)

f_primary <- file.path(out_tab, "ALL_layers_dbRDA_terms_EXACT099_primary.csv")
f_blocked <- file.path(out_tab, "ALL_layers_dbRDA_terms_siteBlocked_REVIEWER.csv")
f_disp    <- file.path(out_tab, "ALL_layers_betadisper_REVIEWER.csv")
f_sens    <- file.path(out_tab, "ALL_layers_site_group_sensitivity_REVIEWER.csv")
f_flags   <- file.path(out_tab, "ALL_layers_reviewer_flags.csv")

stopifnot(
  file.exists(f_primary),
  file.exists(f_blocked),
  file.exists(f_disp),
  file.exists(f_sens),
  file.exists(f_flags)
)

primary <- read_csv(f_primary, show_col_types = FALSE)
blocked <- read_csv(f_blocked, show_col_types = FALSE)
disp    <- read_csv(f_disp,    show_col_types = FALSE)
sens    <- read_csv(f_sens,    show_col_types = FALSE)
flags   <- read_csv(f_flags,   show_col_types = FALSE)

readme <- tibble::tribble(
  ~sheet, ~description,
  "S24a_README", "Description of sheets in Supplementary Table S24.",
  "S24b_primary_dbRDA", "Primary 099-style Bray-Curtis dbRDA term tests with core as a conditioned term and 9,999 free permutations.",
  "S24c_siteBlocked_dbRDA", "Reviewer sensitivity dbRDA tests using permutations restricted within core.",
  "S24d_PERMDISP", "PERMDISP/betadisper tests for homogeneity of multivariate dispersion globally and within core.",
  "S24e_site_group_sensitivity", "Leave-one-site-out, no-Marine and no-J4-Transient sensitivity analyses.",
  "S24f_reviewer_flags", "Compact reviewer-facing interpretation flags comparing primary and sensitivity results."
)

wb <- createWorkbook()

addWorksheet(wb, "S24a_README")
writeData(wb, "S24a_README", readme)

addWorksheet(wb, "S24b_primary_dbRDA")
writeData(wb, "S24b_primary_dbRDA", primary)

addWorksheet(wb, "S24c_siteBlocked_dbRDA")
writeData(wb, "S24c_siteBlocked_dbRDA", blocked)

addWorksheet(wb, "S24d_PERMDISP")
writeData(wb, "S24d_PERMDISP", disp)

addWorksheet(wb, "S24e_site_group_sensitivity")
writeData(wb, "S24e_site_group_sensitivity", sens)

addWorksheet(wb, "S24f_reviewer_flags")
writeData(wb, "S24f_reviewer_flags", flags)

# Make columns readable
for (sh in names(wb)) {
  setColWidths(wb, sh, cols = 1:50, widths = "auto")
  freezePane(wb, sh, firstRow = TRUE)
}

saveWorkbook(wb, s24_file, overwrite = TRUE)


