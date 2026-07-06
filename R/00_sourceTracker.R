# =============================================================================
# sourcetracker.R 
# =============================================================================

# ---- 0. Packages ------------------------------------------------------------
pkgs <- c("dplyr","tidyr","tibble","readr","ggplot2","scales",
          "ggrepel","pROC","RColorBrewer","viridisLite")
invisible(lapply(pkgs, function(p) {
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p, quiet = TRUE)
  library(p, character.only = TRUE)
}))

# ---- 1. Paths ---------------------------------------------------------------
base_dir <- normalizePath("~/Documents/UiO/Stickelbacks", mustWork = TRUE)
out_fig  <- "/Users/tubartol/Documents/UiO/Stickelbacks/manuscript_final/figures" 
out_tab  <- "/Users/tubartol/Documents/UiO/Stickelbacks/manuscript_final/tabels"
out_rds  <- "/Users/tubartol/Documents/UiO/Stickelbacks/manuscript_final/dataframes"

# RDS inputs
f_st_fit   <- file.path(out_rds, "sourcetracker_st_fit.rds")
f_train    <- file.path(out_rds, "sourcetracker_results_train.rds")
f_propmat  <- file.path(out_rds, "sourcetracker_sink_propmat.rds")
f_sdmat    <- file.path(out_rds, "sourcetracker_sink_prop_sd_mat.rds")
f_sinkmeta <- file.path(out_rds, "sourcetracker_sink_meta_with_proportions.rds")


stopifnot(
  file.exists(f_st_fit),  file.exists(f_train),
  file.exists(f_propmat), file.exists(f_sdmat), file.exists(f_sinkmeta)
)

# ---- 2. Shared aesthetics ---------------------------------------------------
env_order <- c("Marine", "Transient", "Freshwater")
cols_env  <- c(Marine = "#CD5C5C", Transient = "#71797E", Freshwater = "#4682B4")

cols_source <- c(
  "Human"            = "#FD4179",
  "labcontamination" = "#D3ECD7",
  "Lake Finland"     = "#9195F6",
  "Lake Norway"      = "#E6CF32",
  "Marine Norway"    = "#FCB1C6",
  "Stickleback"      = "#00A676",
  "Unknown"          = "#C0C0C0"
)

# Single authoritative theme object — theme_fig1 is an alias
theme_st <- theme_bw(base_size = 12) +
  theme(
    panel.grid       = element_blank(),
    axis.text        = element_text(size = 12),
    strip.background = element_rect(fill = "grey92", colour = NA),
    strip.text       = element_text(size = 11, face = "bold"),
    legend.text      = element_text(size = 10),
    legend.title     = element_text(size = 10, face = "bold")
  )
theme_fig1 <- theme_st   # alias for consistency with other scripts

save_panel <- function(plot, name, w, h) {
  ggsave(file.path(out_fig, paste0(name, ".svg")), plot,
         width = w, height = h, device = "svg")
  ggsave(file.path(out_fig, paste0(name, ".pdf")), plot,
         width = w, height = h, device = "pdf")
  message("Saved: ", name)
}

# ---- 3. Load & align data ---------------------------------------------------
st_fit        <- readRDS(f_st_fit)
results_train <- readRDS(f_train)
sink_propmat  <- as.matrix(readRDS(f_propmat))
sink_sdmat    <- as.matrix(readRDS(f_sdmat))
sink_meta_full <- readRDS(f_sinkmeta) %>%
  mutate(SampleID = as.character(SampleID))

meta_raw <- read.csv(
  file.path(my_dir, "meta_ord37_clean.csv"),
  row.names = 1
)

# Align matrices to metadata row order
idx_prop <- match(sink_meta_full$SampleID, rownames(sink_propmat))
idx_sd   <- match(sink_meta_full$SampleID, rownames(sink_sdmat))

# Fail hard if any SampleID is missing from matrices (match() returns NA silently)
stopifnot(!anyNA(idx_prop), !anyNA(idx_sd))

sink_propmat <- sink_propmat[idx_prop, , drop = FALSE]
sink_sdmat   <- sink_sdmat[idx_sd,   , drop = FALSE]

stopifnot(identical(rownames(sink_propmat), sink_meta_full$SampleID))
stopifnot(identical(rownames(sink_sdmat),   sink_meta_full$SampleID))

# Row-sum check: tight tolerance — SourceTracker2 proportions must sum to 1
rs <- rowSums(sink_propmat)
if (any(abs(rs - 1) > 1e-3))
  stop("Row sums deviate > 0.001 from 1.0 for samples: ",
       paste(rownames(sink_propmat)[abs(rs - 1) > 1e-3], collapse = ", "),
       "\nCheck rarefaction settings in upstream SourceTracker2 run.")

# Clean column names (underscores → spaces for display)
colnames(sink_propmat) <- gsub("_", " ", colnames(sink_propmat))
colnames(sink_sdmat)   <- gsub("_", " ", colnames(sink_sdmat))


# Restrict both matrices and metadata to samples present in meta_raw
keep_samples <- intersect(sink_meta_full$SampleID, meta_raw$sample)
sink_meta_full <- sink_meta_full %>% filter(SampleID %in% keep_samples)
sink_propmat   <- sink_propmat[keep_samples, , drop = FALSE]
sink_sdmat     <- sink_sdmat[keep_samples,   , drop = FALSE]

stopifnot(identical(rownames(sink_propmat), sink_meta_full$SampleID))

row.names(meta_raw) <- meta_raw$sample
meta_raw$SampleID <- meta_raw$sample

# Merge environment metadata into sink_meta if missing
if (!"EnvironmentCombined" %in% names(sink_meta_full)) {
  sink_meta_full <- sink_meta_full %>%
    left_join(
      meta_raw %>%
        select(SampleID, EnvironmentCombined, Site_clean, depth_mid_cm),
      by = "SampleID"
    )
}

sink_meta_full <- sink_meta_full %>%
  mutate(EnvironmentCombined = factor(EnvironmentCombined, levels = env_order))

# ---- 4. Long format ---------------------------------------------------------
props_long <- as.data.frame(sink_propmat) %>%
  tibble::rownames_to_column("SampleID") %>%
  pivot_longer(-SampleID, names_to = "SourceEnv", values_to = "Fraction") %>%
  left_join(
    sink_meta_full %>% select(SampleID, EnvironmentCombined, Site_clean, depth_mid_cm),
    by = "SampleID"
  ) %>%
  mutate(
    EnvironmentCombined = factor(EnvironmentCombined, levels = env_order),
    SourceEnv           = factor(SourceEnv, levels = names(cols_source))
  )

write_csv(props_long, file.path(out_tab, "ST_sink_fractions_long37.csv"))

# ---- 5. Environment-level summary -------------------------------------------
# Per-sample proportions already sum to 1 (verified above).
# Average proportions per environment; do NOT renormalise after averaging —
# the mean of unit-sum vectors is not guaranteed to be unit-sum, and forcing
# it would distort the Unknown fraction.
env_counts <- props_long %>%
  group_by(EnvironmentCombined) %>%
  summarise(n = n_distinct(SampleID), .groups = "drop")

# Build x-axis labels with n
env_labels <- setNames(
  paste0(as.character(env_counts$EnvironmentCombined),
         "\n(n=", env_counts$n, ")"),
  as.character(env_counts$EnvironmentCombined)
)

source_env_sum <- props_long %>%
  group_by(EnvironmentCombined, SourceEnv) %>%
  summarise(
    mean_frac = mean(Fraction, na.rm = TRUE),
    sd_frac   = sd(Fraction,   na.rm = TRUE),
    .groups   = "drop"
  )

# Sanity: mean_frac should sum to ~1 per environment (within floating-point noise)
env_row_check <- source_env_sum %>%
  group_by(EnvironmentCombined) %>%
  summarise(s = sum(mean_frac), .groups = "drop")
if (any(abs(env_row_check$s - 1) > 0.01))
  warning("mean_frac does not sum to 1 per environment — check upstream row sums.")

write_csv(source_env_sum, file.path(out_tab, "ST_env_level_mean_fractions37.csv"))

# ---- ST1: Stacked bar — environment level -----------------------------------
# Caption builds n per environment from env_counts (character comparison, not factor)
get_n <- function(env) {
  env_counts %>%
    filter(as.character(EnvironmentCombined) == env) %>%
    pull(n)
}

p_ST1 <- ggplot(source_env_sum,
                aes(x = EnvironmentCombined, y = mean_frac, fill = SourceEnv)) +
  geom_col(colour = "black", linewidth = 0.25) +
  scale_y_continuous(labels = percent_format(accuracy = 1), expand = c(0, 0)) +
  scale_x_discrete(labels = env_labels) +
  scale_fill_manual(values = cols_source, name = "Source", drop = FALSE) +
  labs(
    y       = "Mean fraction of sources",
    x       = NULL
  ) +
  theme_st +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 11))

save_panel(p_ST1, "FigST1_stacked_bar_env37", w = 3.8, h = 2.3)

# ---- ST2: Stacked bar — environment × site ----------------------------------
source_site_sum <- props_long %>%
  group_by(Site_clean, EnvironmentCombined, SourceEnv) %>%
  summarise(mean_frac = mean(Fraction, na.rm = TRUE), .groups = "drop")

p_ST2 <- ggplot(source_site_sum,
                aes(x = EnvironmentCombined, y = mean_frac, fill = SourceEnv)) +
  geom_col(colour = "black", linewidth = 0.2) +
  facet_wrap(~ Site_clean, labeller = label_both) +
  scale_y_continuous(labels = percent_format(accuracy = 1), expand = c(0, 0)) +
  scale_fill_manual(values = cols_source, name = "Source", drop = FALSE) +
  labs(y = "Mean fraction of sources (averaged across samples)", x = NULL) +
  theme_st +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 11))

save_panel(p_ST2, "FigST2_stacked_bar_env_site37", w = 7, h = 3.5)

# ---- Contamination boxplot helper -------------------------------------------
# threshold: label samples above this fraction (set NULL to suppress labels)
# NOTE: threshold values are precautionary cut-offs (5% lab, 2.5% human),
# not statistically derived. Document in methods if you use them as exclusion criteria.
make_contam_box <- function(df, yvar, ylabel, ymax = NULL, threshold = NULL) {
  p <- ggplot(df,
              aes(x    = EnvironmentCombined,
                  y    = .data[[yvar]],
                  fill = EnvironmentCombined)) +
    geom_boxplot(outlier.shape = NA, alpha = 0.55, linewidth = 0.5) +
    geom_jitter(shape = 21, width = 0.12, size = 2.5, alpha = 0.9)
  
  if (!is.null(threshold)) {
    lab_data <- df %>% filter(.data[[yvar]] > threshold)
    if (nrow(lab_data) > 0) {
      p <- p + geom_text_repel(
        data           = lab_data,
        aes(x = EnvironmentCombined, y = .data[[yvar]], label = SampleID),
        inherit.aes    = FALSE,
        size           = 2.8,
        box.padding    = 0.3,
        max.overlaps   = Inf,
        segment.colour = "grey50"
      )
    }
  }
  
  p <- p +
    scale_fill_manual(values = cols_env, guide = "none") +
    scale_x_discrete(labels = env_labels) +
    labs(x = NULL, y = ylabel)
  
  if (!is.null(ymax)) {
    p <- p + scale_y_continuous(labels = percent_format(accuracy = 0.1),
                                limits = c(0, ymax))
  } else {
    p <- p + scale_y_continuous(labels = percent_format(accuracy = 0.1))
  }
  
  p + theme_st + theme(axis.text.x = element_text(angle = 30, hjust = 1))
}

# Per-sample wide table for boxplots
sink_wide <- as.data.frame(sink_propmat) %>%
  tibble::rownames_to_column("SampleID") %>%
  left_join(
    sink_meta_full %>% select(SampleID, EnvironmentCombined, Site_clean, depth_mid_cm),
    by = "SampleID"
  ) %>%
  mutate(EnvironmentCombined = factor(EnvironmentCombined, levels = env_order))

# Identify columns — fail hard if not found
lab_col   <- grep("lab", colnames(sink_wide), ignore.case = TRUE, value = TRUE)[1]
human_col <- grep("^Human$", colnames(sink_wide), ignore.case = TRUE, value = TRUE)[1]
unk_col   <- grep("^Unknown$", colnames(sink_wide), ignore.case = TRUE, value = TRUE)[1]

if (is.na(lab_col))   stop("Cannot find labcontamination column in sink_propmat")
if (is.na(human_col)) stop("Cannot find Human column in sink_propmat")
if (is.na(unk_col))   stop("Cannot find Unknown column in sink_propmat")

message("Columns found — lab: ", lab_col, " | human: ", human_col, " | unknown: ", unk_col)

# ---- ST3: Lab fraction ------------------------------------------------------
p_ST3 <- make_contam_box(sink_wide, lab_col,
                         "Lab contamination fraction (SourceTracker2)",
                         threshold = 0.05)
save_panel(p_ST3, "FigST3_lab_fraction_env", w = 2.8, h = 2.3)
# 082 raus alsmost 10% contamination

# ---- 2. Full source fraction profile for the outlier ------------------------
cat("\n=== SourceTracker fractions ===\n")
sink_propmat[outlier_id, , drop = FALSE] %>%
  as.data.frame() %>%
  tibble::rownames_to_column("SampleID") %>%
  pivot_longer(-SampleID, names_to = "Source", values_to = "Fraction") %>%
  arrange(desc(Fraction)) %>%
  mutate(Fraction_pct = round(Fraction * 100, 2)) %>%
  print(n = Inf)

# ---- 3. SD for the outlier (assignment stability) ---------------------------
cat("\n=== SourceTracker SDs ===\n")
sink_sdmat[outlier_id, , drop = FALSE] %>%
  as.data.frame() %>%
  tibble::rownames_to_column("SampleID") %>%
  pivot_longer(-SampleID, names_to = "Source", values_to = "SD") %>%
  arrange(desc(SD)) %>%
  print(n = Inf)

# ---- 5. Kitome genus composition for the outlier ----------------------------
# Pull raw (pre-kitome-filter) relative abundances for known lab genera
cat("\n=== Kitome genera in outlier (prok_genus_FINAL_long) ===\n")
prok_genus_FINAL_long %>%
  filter(sample == outlier_id,
         taxon %in% c(kitome_genera_ref, definite_contaminants)) %>%
  select(sample, taxon, reads, relAb, kitome_flag) %>%
  arrange(desc(relAb)) %>%
  print(n = Inf)


outlier_id <- "SRR27759082"

# Source fractions + SDs
outlier_fractions <- sink_propmat[outlier_id, , drop = FALSE] %>%
  as.data.frame() %>%
  tibble::rownames_to_column("SampleID") %>%
  pivot_longer(-SampleID, names_to = "Source", values_to = "Fraction") %>%
  left_join(
    sink_sdmat[outlier_id, , drop = FALSE] %>%
      as.data.frame() %>%
      tibble::rownames_to_column("SampleID") %>%
      pivot_longer(-SampleID, names_to = "Source", values_to = "SD"),
    by = c("SampleID", "Source")
  ) %>%
  mutate(
    CV            = round(SD / Fraction, 3),
    Fraction_pct  = round(Fraction * 100, 2),
    SD_pct        = round(SD * 100, 3)
  ) %>%
  arrange(desc(Fraction)) %>%
  select(Source, Fraction_pct, SD_pct, CV)

# Kitome genera in this sample
outlier_kitome <- prok_genus_FINAL_long %>%
  filter(sample == outlier_id,
         taxon %in% c(kitome_genera_ref, definite_contaminants)) %>%
  select(taxon, reads, relAb_pct = relAb, kitome_flag) %>%
  mutate(relAb_pct = round(relAb_pct * 100, 4)) %>%
  arrange(desc(relAb_pct))

# J4 Freshwater neighbour comparison
neighbour_tab <- sink_wide %>%
  filter(Site_clean == "J4", EnvironmentCombined == "Freshwater") %>%
  select(
    SampleID, depth_mid_cm,
    lab_frac  = all_of(lab_col),
    unk_frac  = all_of(unk_col),
    hum_frac  = all_of(human_col)
  ) %>%
  mutate(
    across(c(lab_frac, unk_frac, hum_frac), ~ round(.x * 100, 2)),
    outlier = SampleID == outlier_id
  ) %>%
  arrange(depth_mid_cm)

# Write tables
write_csv(outlier_fractions,
          file.path(out_tab, "DIAG_SRR27759082_source_fractions.csv"))
write_csv(outlier_kitome,
          file.path(out_tab, "DIAG_SRR27759082_kitome_genera.csv"))
write_csv(neighbour_tab,
          file.path(out_tab, "DIAG_SRR27759082_J4_freshwater_neighbours.csv"))



# ---- 6. Compare outlier to site/depth neighbours ----------------------------
# J4 Freshwater samples — are the neighbours clean?
cat("\n=== J4 Freshwater neighbours (sorted by depth) ===\n")
sink_wide %>%
  filter(Site_clean == "J4", EnvironmentCombined == "Freshwater")

# =============================================================================
# Table: SourceTracker2 contamination summary (for Supp Table)
# =============================================================================

# ---- Per-sample summary (one row per sample) --------------------------------
st_sample_summary <- sink_wide %>%
  select(
    SampleID, Site_clean, EnvironmentCombined, depth_mid_cm,
    lab_frac  = all_of(lab_col),
    unk_frac  = all_of(unk_col),
    hum_frac  = all_of(human_col)
  ) %>%
  mutate(
    lab_frac_pct  = round(lab_frac  * 100, 3),
    unk_frac_pct  = round(unk_frac  * 100, 2),
    hum_frac_pct  = round(hum_frac  * 100, 3),
    outlier_lab   = SampleID == "SRR27759082"
  ) %>%
  select(-lab_frac, -unk_frac, -hum_frac) %>%
  arrange(EnvironmentCombined, depth_mid_cm)

write_csv(st_sample_summary,
          file.path(out_tab, "TableS_ST_per_sample_contamination.csv"))


# ---- ST4: Human fraction ----------------------------------------------------
p_ST4 <- make_contam_box(sink_wide, human_col,
                         "Human fraction (SourceTracker2)",
                         ymax = 0.10, threshold = 0.025)
save_panel(p_ST4, "FigST4_human_fraction_env", w = 2.8, h = 2.3)

# ---- ST5: Unknown fraction --------------------------------------------------
p_ST5 <- make_contam_box(sink_wide, unk_col,
                         "Unknown fraction (SourceTracker2)")
save_panel(p_ST5, "FigST5_unknown_fraction_env", w = 3.5, h = 3.8)

write_csv(sink_wide, file.path(out_tab, "ST_sink_wide_with_meta.csv"))

# ---- ST6: LOOCV confusion heatmap -------------------------------------------
# This assesses source panel resolution, NOT sink contamination estimation.
train_props <- results_train$proportions   # matrix: rows = source samples, cols = source envs
train_ids   <- results_train$samplenames
env_names   <- colnames(train_props)

true_envs_full <- st_fit$envs
ids_full       <- rownames(st_fit$train)
stopifnot(setequal(train_ids, ids_full))
true_envs <- true_envs_full[match(train_ids, ids_full)]

# Predicted class = argmax of posterior proportions
pred_envs <- env_names[max.col(train_props, ties.method = "first")]

# Per-class accuracy
conf_mat <- table(True = true_envs, Predicted = pred_envs)
acc      <- diag(conf_mat) / rowSums(conf_mat)
acc_df   <- tibble(
  Source   = names(acc),
  Accuracy = as.numeric(acc),
  n        = as.integer(rowSums(conf_mat))
)
write_csv(acc_df, file.path(out_tab, "ST_LOOCV_accuracy.csv"))

# AUC — use posterior proportion as the score, not the binary predicted label
auc_df <- bind_rows(lapply(env_names, function(env) {
  y <- as.integer(true_envs == env)
  if (length(unique(y)) < 2)
    return(tibble(Source = env, AUC = NA_real_))
  score <- as.numeric(train_props[, env])   # continuous score, not argmax
  roc_obj <- tryCatch(pROC::roc(y, score, quiet = TRUE, direction = "<"),
                      error = function(e) NULL)
  tibble(Source = env, AUC = if (is.null(roc_obj)) NA_real_ else as.numeric(roc_obj$auc))
}))
write_csv(auc_df, file.path(out_tab, "ST_LOOCV_AUC.csv"))

# Confusion heatmap — use SourceTracker-defined source order, not alphabetical
source_levels <- gsub("_", " ", env_names)

conf_df <- as.data.frame(conf_mat) %>%
  rename(TrueEnv = True, PredEnv = Predicted) %>%
  group_by(TrueEnv) %>%
  mutate(n_true = sum(Freq), prop = Freq / n_true) %>%
  ungroup() %>%
  mutate(
    TrueEnv = factor(gsub("_", " ", TrueEnv), levels = source_levels),
    PredEnv = factor(gsub("_", " ", PredEnv), levels = source_levels),
    label   = ifelse(Freq > 0, sprintf("%d\n(%.0f%%)", Freq, 100 * prop), "")
  )

p_ST6 <- ggplot(conf_df, aes(x = PredEnv, y = TrueEnv, fill = prop)) +
  geom_tile(colour = "white", linewidth = 0.5) +
  geom_text(aes(label = label), size = 3, lineheight = 0.85) +
  scale_fill_gradient(low = "white", high = "#2C4B27",
                      name = "Prop.\nwithin\ntrue env",
                      limits = c(0, 1)) +
  labs(
    x       = "Predicted source environment",
    y       = "True source environment",
    caption = paste0(
      "LOOCV confusion matrix on source training samples only (argmax prediction).\n",
      "This assesses reference panel resolution — NOT sink contamination estimation.\n",
      "Diagonal = correctly classified."
    )
  ) +
  theme_st +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

save_panel(p_ST6, "FigST6_LOOCV_confusion", w = 6, h = 4.5)

# ---- ST7: Per-sample heatmap ------------------------------------------------
# sqrt transform: highlights small non-Unknown fractions — stated in caption
sample_order <- sink_meta_full %>%
  arrange(EnvironmentCombined, depth_mid_cm) %>%
  pull(SampleID)

heat_df <- props_long %>%
  mutate(
    SampleID  = factor(SampleID, levels = sample_order),
    Fraction  = pmax(Fraction, 0)
  ) %>%
  filter(!is.na(SampleID))

p_ST7 <- ggplot(heat_df, aes(x = SampleID, y = SourceEnv, fill = Fraction)) +
  geom_tile(colour = NA) +
  facet_grid(~ EnvironmentCombined, scales = "free_x", space = "free_x") +
  scale_fill_viridis_c(
    name   = "Fraction",
    option = "plasma",
    limits = c(0, 1),
    labels = percent_format(accuracy = 1),
    trans  = "sqrt"   # sqrt emphasises small contamination signals vs dominant Unknown
  ) +
  labs(
    x       = "Sample (ordered by environment × depth)",
    y       = "Source environment",
    caption = paste0(
      "Fill: sqrt-transformed SourceTracker2 fraction to emphasise small non-Unknown signals.\n",
      "Unknown fraction dominates all samples — expected for ancient sediment communities."
    )
  ) +
  theme_st +
  theme(
    axis.text.x   = element_text(size = 7, angle = 90, vjust = 0.5),
    axis.text.y   = element_text(size = 10),
    panel.spacing = unit(0.15, "lines")
  )

save_panel(p_ST7, "FigST7_persample_heatmap", w = 10, h = 3)

# ---- ST8: Sink stability ----------------------------------------------------
# Stability metric: coefficient of variation (SD/prop), not SD alone.
# CV is scale-invariant — avoids flagging high-Unknown samples purely due to
# their large absolute SD.
top_src_idx  <- apply(sink_propmat, 1, which.max)
top_src_name <- colnames(sink_propmat)[top_src_idx]
top_src_prop <- apply(sink_propmat, 1, max)
top_src_sd   <- sink_sdmat[cbind(seq_len(nrow(sink_sdmat)), top_src_idx)]

stab_df <- tibble(
  SampleID     = rownames(sink_propmat),
  TopSource    = top_src_name,
  TopProp      = as.numeric(top_src_prop),
  TopPropSD    = as.numeric(top_src_sd),
  TopPropCV    = as.numeric(top_src_sd) / as.numeric(top_src_prop),
  Unstable     = TopPropCV > 0.30   # CV > 30% flagged as unstable
) %>%
  left_join(
    sink_meta_full %>% select(SampleID, EnvironmentCombined, depth_mid_cm),
    by = "SampleID"
  ) %>%
  mutate(EnvironmentCombined = factor(EnvironmentCombined, levels = env_order))

write_csv(stab_df, file.path(out_tab, "ST_sink_stability.csv"))

p_ST8 <- ggplot(stab_df,
                aes(x = TopProp, y = TopPropCV,
                    fill  = EnvironmentCombined,
                    shape = Unstable)) +
  geom_hline(yintercept = 0.30, linetype = "dashed",
             colour = "grey50", linewidth = 0.6) +
  geom_point(size = 3, alpha = 0.85) +
  geom_text_repel(
    data           = stab_df %>% filter(Unstable),
    aes(label      = SampleID),
    size           = 2.8,
    box.padding    = 0.3,
    max.overlaps   = Inf,
    segment.colour = "grey50"
  ) +
  scale_fill_manual(values = cols_env, name = "Environment") +
  scale_shape_manual(
    values = c(`FALSE` = 21, `TRUE` = 24),   # 21 = filled circle, 24 = filled triangle
    labels = c("Stable (CV ≤ 0.30)", "Unstable (CV > 0.30)"),
    name   = "Assignment"
  ) +
  annotate("text", x = Inf, y = 0.305, hjust = 1.05, vjust = -0.2,
           label = "CV = 0.30 threshold", size = 3, colour = "grey40") +
  labs(
    x       = "Top source proportion",
    y       = "CV of top source proportion (SD / prop)",
    caption = "CV is scale-invariant — avoids false-flagging high-Unknown samples."
  ) +
  theme_st

save_panel(p_ST8, "FigST8_sink_stability", w = 4.5, h = 3.5)

# =============================================================================
# ST9 / ST10: Unknown-like taxon analysis
# =============================================================================

# Taxonomic rank column vector — renamed to avoid collision with meta_cols
# from the ecological filtering script
tax_rank_cols <- c("taxonomy_id","name","rank","domain","phylum",
                   "class","order","family","genus","species")

K_src    <- readRDS(file.path(out_rds, "K_src_species.rds"))
K_sink   <- readRDS(file.path(out_rds, "K_sink_species.rds"))
meta_all <- readRDS(file.path(out_rds, "meta_all.rds"))

map_src <- meta_all %>%
  filter(SourceSink == "source") %>%
  select(SampleID, SourceEnv = Env)

# Source species matrix — long format (labelled source samples only)
K_src_df <- as.data.frame(K_src)
src_sample_cols     <- setdiff(colnames(K_src_df), tax_rank_cols)
src_sample_cols_use <- intersect(src_sample_cols, map_src$SampleID)

cat("Source samples in matrix: ", length(src_sample_cols), "\n")
cat("Source samples with labels:", length(src_sample_cols_use), "\n")

src_long <- K_src_df %>%
  select(all_of(tax_rank_cols), all_of(src_sample_cols_use)) %>%
  pivot_longer(cols = all_of(src_sample_cols_use),
               names_to  = "SampleID",
               values_to = "count") %>%
  filter(count > 0) %>%
  left_join(map_src, by = "SampleID") %>%
  mutate(Taxon = species)

stopifnot(sum(is.na(src_long$SourceEnv)) == 0)

# Sink species matrix — long format
K_sink_df        <- as.data.frame(K_sink)
sink_sample_cols <- setdiff(colnames(K_sink_df), tax_rank_cols)
sink_sample_cols <- intersect(sink_sample_cols, sink_meta_full$SampleID)

sink_long <- K_sink_df %>%
  select(all_of(tax_rank_cols), all_of(sink_sample_cols)) %>%
  pivot_longer(cols = all_of(sink_sample_cols),
               names_to  = "SampleID",
               values_to = "count") %>%
  filter(count > 0) %>%
  mutate(Taxon = species) %>%
  left_join(
    sink_meta_full %>% select(SampleID, EnvironmentCombined, depth_mid_cm, Site_clean),
    by = "SampleID"
  )

cat("\nSink long table environment distribution:\n")
print(table(sink_long$EnvironmentCombined, useNA = "ifany"))

# ---------------------------------------------------------------------------
# "Unknown-like" taxa: taxa enriched in sinks relative to ALL source environments
# combined. This is NOT taxa broadly distributed across sources — that definition
# (used in earlier draft) conflates "cosmopolitan in modern sources" with
# "not captured by source panel".
# ---------------------------------------------------------------------------
source_totals <- src_long %>%
  group_by(genus) %>%
  summarise(total_in_sources = sum(count), .groups = "drop")

sink_totals <- sink_long %>%
  group_by(genus) %>%
  summarise(total_in_sinks = sum(count), .groups = "drop")

sink_vs_source <- sink_totals %>%
  left_join(source_totals, by = "genus") %>%
  mutate(
    total_in_sources = replace_na(total_in_sources, 0),
    # Sink enrichment ratio with pseudocount to avoid division by zero
    sink_enrichment  = total_in_sinks / (total_in_sources + 1)
  )

# Taxa genuinely enriched in sediment sinks vs modern source panel
unknown_like_taxa <- sink_vs_source %>%
  filter(
    total_in_sinks  >= 100,    # present at sufficient depth in sinks
    sink_enrichment >= 10      # ≥10× more reads in sinks than in sources
  ) %>%
  arrange(desc(sink_enrichment))

cat("Unknown-like taxa (sink-enriched):", nrow(unknown_like_taxa), "\n")
head(unknown_like_taxa, 10)

write.csv(unknown_like_taxa,
          file = file.path(out_tab, "ST_unknown_like_taxa_from_sinks_genus.csv"),
          row.names = FALSE)

# Per-environment breakdown of unknown-like taxa in sinks
sink_unknown_like <- sink_long %>%
  semi_join(unknown_like_taxa %>% select(genus), by = "genus")

sink_unknown_like_summary <- sink_unknown_like %>%
  group_by(genus, EnvironmentCombined) %>%
  summarise(
    total_reads_sink = sum(count),
    n_samples        = n_distinct(SampleID),
    .groups          = "drop"
  ) %>%
  group_by(genus) %>%
  mutate(
    total_reads_all_envs = sum(total_reads_sink),
    frac_reads_env       = total_reads_sink / total_reads_all_envs
  ) %>%
  ungroup()

write.csv(sink_unknown_like_summary,
          file = file.path(out_tab, "ST_unknown_like_taxa_in_sinks_genus.csv"),
          row.names = FALSE)

# ---- ST10: Top 20 sink-enriched taxa barplot --------------------------------
top_n_taxa <- 20

top_unk_taxa <- sink_unknown_like_summary %>%
  group_by(genus) %>%
  summarise(total_reads_all_envs = max(total_reads_all_envs), .groups = "drop") %>%
  arrange(desc(total_reads_all_envs)) %>%
  slice_head(n = top_n_taxa) %>%
  pull(genus)

plot_df_st10 <- sink_unknown_like_summary %>%
  filter(genus %in% top_unk_taxa) %>%
  mutate(genus = factor(genus, levels = rev(top_unk_taxa)))

p_ST10 <- ggplot(plot_df_st10,
                 aes(x = total_reads_sink, y = genus,
                     fill = EnvironmentCombined)) +
  geom_col(position = "stack") +
  scale_fill_manual(values = cols_env, name = "Environment", drop = FALSE) +
  scale_x_continuous(labels = comma_format()) +
  labs(
    x       = "Total reads in sediment sinks",
    y       = NULL,
    caption = paste0(
      "Top ", top_n_taxa, " sink-enriched species (≥10× more reads in sinks than in all source samples combined).\n",
      "These taxa constitute the putative sediment-endemic signal assigned to 'Unknown' by SourceTracker2."
    )
  ) +
  theme_st +
  theme(axis.text.y = element_text(face = "italic", size = 9))

save_panel(p_ST10, "FigST10_top_unknown_taxa", w = 7, h = 5)

# ---- Per-environment summary (three rows) -----------------------------------
st_env_summary <- bind_rows(
  # Lab contamination
  sink_wide %>%
    group_by(EnvironmentCombined) %>%
    summarise(
      Source    = "labcontamination",
      n         = n(),
      mean_pct  = round(mean(.data[[lab_col]])   * 100, 3),
      sd_pct    = round(sd(.data[[lab_col]])     * 100, 3),
      median_pct= round(median(.data[[lab_col]]) * 100, 3),
      IQR_lo    = round(quantile(.data[[lab_col]], 0.25) * 100, 3),
      IQR_hi    = round(quantile(.data[[lab_col]], 0.75) * 100, 3),
      max_pct   = round(max(.data[[lab_col]])    * 100, 3),
      .groups = "drop"
    ),
  # Human
  sink_wide %>%
    group_by(EnvironmentCombined) %>%
    summarise(
      Source    = "Human",
      n         = n(),
      mean_pct  = round(mean(.data[[human_col]])   * 100, 3),
      sd_pct    = round(sd(.data[[human_col]])     * 100, 3),
      median_pct= round(median(.data[[human_col]]) * 100, 3),
      IQR_lo    = round(quantile(.data[[human_col]], 0.25) * 100, 3),
      IQR_hi    = round(quantile(.data[[human_col]], 0.75) * 100, 3),
      max_pct   = round(max(.data[[human_col]])    * 100, 3),
      .groups = "drop"
    ),
  # Unknown
  sink_wide %>%
    group_by(EnvironmentCombined) %>%
    summarise(
      Source    = "Unknown",
      n         = n(),
      mean_pct  = round(mean(.data[[unk_col]])   * 100, 2),
      sd_pct    = round(sd(.data[[unk_col]])     * 100, 2),
      median_pct= round(median(.data[[unk_col]]) * 100, 2),
      IQR_lo    = round(quantile(.data[[unk_col]], 0.25) * 100, 2),
      IQR_hi    = round(quantile(.data[[unk_col]], 0.75) * 100, 2),
      max_pct   = round(max(.data[[unk_col]])    * 100, 2),
      .groups = "drop"
    )
) %>%
  arrange(Source, EnvironmentCombined)

write_csv(st_env_summary,
          file.path(out_tab, "TableS_ST_env_contamination_summary.csv"))

# ---- Unknown-like taxa table ------------------------------------------------
# Join sink_enrichment back to per-environment breakdown
unknown_like_full <- unknown_like_taxa %>%
  left_join(
    sink_unknown_like_summary %>%
      select(genus, EnvironmentCombined, total_reads_sink,
             n_samples, frac_reads_env) %>%
      pivot_wider(
        names_from  = EnvironmentCombined,
        values_from = c(total_reads_sink, n_samples, frac_reads_env),
        names_glue  = "{.value}_{EnvironmentCombined}"
      ),
    by = "genus"
  ) %>%
  mutate(sink_enrichment = round(sink_enrichment, 1)) %>%
  arrange(desc(total_in_sinks))

write_csv(unknown_like_full,
          file.path(out_tab, "TableS_ST_unknown_like_taxa.csv"))


# Rebuild sink_unknown_like_summary cleanly — deduplicate before pivoting
sink_unknown_like_summary_clean <- sink_unknown_like %>%
  group_by(genus, EnvironmentCombined) %>%
  summarise(
    total_reads_sink = sum(count),
    n_samples        = n_distinct(SampleID),
    .groups          = "drop"
  ) %>%
  group_by(genus) %>%
  mutate(
    total_reads_all_envs = sum(total_reads_sink),
    frac_reads_env       = total_reads_sink / total_reads_all_envs
  ) %>%
  ungroup()

# Verify: one row per (Taxon, EnvironmentCombined)
stopifnot(
  sink_unknown_like_summary_clean %>%
    count(genus, EnvironmentCombined) %>%
    pull(n) %>%
    max() == 1
)

pseudomonas_check <- sink_long %>%
  filter(grepl("Pseudomonas", genus),
         genus %in% unknown_like_taxa$genus) %>%
  group_by(genus, SampleID) %>%
  summarise(reads_sample = sum(count), .groups = "drop") %>%
  group_by(genus) %>%
  summarise(
    total_sink_reads  = sum(reads_sample),
    outlier_reads     = sum(reads_sample[SampleID == "SRR27759082"]),  # 0 if absent
    frac_from_outlier = outlier_reads / total_sink_reads,
    n_samples         = n_distinct(SampleID),
    .groups = "drop"
  ) %>%
  left_join(unknown_like_taxa %>% select(genus, sink_enrichment),
            by = "genus") %>%
  mutate(
    sink_enrichment   = round(sink_enrichment, 1),
    frac_from_outlier = round(frac_from_outlier, 4)
  ) %>%
  arrange(desc(frac_from_outlier))

print(pseudomonas_check, n = Inf)
write_csv(pseudomonas_check,
          file.path(out_tab, "DIAG_pseudomonas_outlier_contribution.csv"))




# ---- 9. Combined supplement figures (two only) ---------------------------
# New (no Stickleback)
colssource <- c(
  Human            = "#FF4B4B",
  labcontamination = "#FFB000",
  `Lake Finland`   = "#46ACC8",
  `Lake Norway`    = "#004E8A",
  `Marine Norway`  = "#7E9CD8",
  Unknown          = "#C0C0C0"
)

if (!requireNamespace("patchwork", quietly = TRUE)) {
  install.packages("patchwork", quiet = TRUE)
}
library(patchwork)

## Figure Sx1: overall contamination overview ------------------------------

# Panel A: mean source fractions per environment (stacked bar)
pST1_sup <- p_ST1 +
  labs(
    title = "A. Mean source fractions per environment",
    y     = "Mean source fraction",
    x     = NULL
  ) +
  theme_fig1 +
  theme(
    plot.title     = element_text(size = 11, face = "bold", hjust = 0),
    legend.position = "right"
  )

# Panel B: lab contamination per sample
pST3_sup <- p_ST3 +
  labs(
    title = "B. Lab contamination per sample",
    y     = "Lab contamination fraction",
    x     = NULL
  ) +
  theme_fig1 +
  theme(
    plot.title = element_text(size = 11, face = "bold", hjust = 0)
  )

# Panel C: human fraction per sample
pST4_sup <- p_ST4 +
  labs(
    title = "C. Human fraction per sample",
    y     = "Human fraction",
    x     = NULL
  ) +
  theme_fig1 +
  theme(
    plot.title = element_text(size = 11, face = "bold", hjust = 0)
  )


# ---- ST10 alternative: horizontal per-sample boxplots by environment -----

topntaxa <- 10

# 1. Identify top 20 sink-enriched taxa (by total reads in sinks)
topunk_taxa <- sink_unknown_like_summary %>%
  group_by(genus) %>%
  summarise(total_reads_all_envs = max(total_reads_sink),
            .groups = "drop") %>%
  arrange(desc(total_reads_all_envs)) %>%
  slice_head(n = topntaxa) %>%
  pull(genus)

# 2. Build per-sample table for those taxa
# sinkunknownlike: Taxon, EnvironmentCombined, SampleID, count
plotdf_st10_long <- sink_unknown_like %>%
  filter(genus %in% topunk_taxa) %>%
  mutate(
    # order taxa by total reads in sinks (same as above)
    Taxon = factor(genus, levels = rev(topunk_taxa)),
    EnvironmentCombined = factor(EnvironmentCombined, levels = env_order),
    log10_reads = log10(count + 1)
  )

plotdf_st10_long <- plotdf_st10_long %>%
  group_by(SampleID) %>%
  mutate(
    total_reads_sample = sum(count),
    rel_abund         = count / total_reads_sample,      # fraction 0–1
    rel_abund_pct     = rel_abund * 100,
    log10_rel_pct     = log10(rel_abund_pct + 1e-4)      # avoid log10(0)
  ) %>%
  ungroup()
# 3. Horizontal boxplots: taxa on y, abundance on x, dodged by environment
pST10_new <- ggplot(
  plotdf_st10_long,
  aes(x = rel_abund_pct,
      y = Taxon,
      fill = EnvironmentCombined)
) +
  geom_boxplot(
    position     = position_dodge(width = 0.7),
    outlier.shape = NA,
    alpha        = 0.5,
    linewidth    = 0.35
  ) +
  geom_jitter(
    aes(fill = EnvironmentCombined),
    position = position_jitterdodge(
      jitter.width  = 0.05,
      jitter.height = 0.2,
      dodge.width   = 0.7
    ),
    size   = 1.2,
    alpha  = 0.9,
    stroke = 0.1,
    pch    = 21
  ) +
  scale_fill_manual(values = cols_env, name = "Environment") +
  labs(
    x = "log10(relative abundance % + 1e-4) per sample",
    y = NULL
  ) +
  theme_fig1 +
  theme(
    panel.grid.major.x = element_line(colour = "grey92", linewidth = 0.3),
    panel.grid.major.y = element_line(colour = "grey92", linewidth = 0.3),
    panel.grid.minor   = element_blank(),
    axis.text.y        = element_text(size = 11, face = "italic"),
    axis.text.x        = element_text(size = 10),
    legend.position    = "none",
    legend.box         = "vertical"
  )

save_panel(pST10_new, "FigST10_topunknowntaxa_horizontal_boxplots", w = 4.6, h = 3.6)
