
library(dplyr); library(ggplot2); library(stringr); library(scales)

s9 <- read.csv("~/Library/CloudStorage/GoogleDrive-th.bartolomaeus@gmail.com/My Drive/MELT/Submission/Supplementary_Tables/Supplementary_Table_S9.csv")

# ── thresholds (single source of truth) ──────────────────────────────────────
thresh_medium_depth   <- 0.10; thresh_medium_breadth <- 0.05
thresh_strict_depth   <- 0.20; thresh_strict_breadth <- 0.10
THRESH_CT <- 0.05; THRESH_GA <- 0.03

# ── short labels for foreground taxa (define BEFORE use) ──────────────────────
short_lab <- function(species) dplyr::case_when(
  species == "Cyanobium sp. NS01"         ~ "Cyanobium NS01",
  species == "Synechococcus sp. SynAce01" ~ "Synechococcus SynAce01",
  species == "Sulfuriferula plumbiphila"  ~ "S. plumbiphila",
  species == "Sulfuriferula sp. GW1"      ~ "Sulfuriferula GW1",
  species == "Chlorobium phaeovibrioides" ~ "C. phaeovibrioides",
  species == "Aeromonas hydrophila"       ~ "A. hydrophila",
  TRUE ~ str_trunc(species, 26)
)

# ── BACKGROUND: every S9 row with non-zero coverage, flagged by evenness ──────
bg_data_plot <- s9 %>%
  filter(mean_depth > 0, breadth > 0) %>%
  mutate(
    breadth_per_depth = breadth / mean_depth,
    depth_breadth_flag = factor(case_when(
      breadth_per_depth > 0.5            ~ "EVEN",
      breadth_per_depth > 0.1            ~ "MODERATE",
      mean_depth > 1 & breadth < 0.05    ~ "HOTSPOT_ARTIFACT",
      TRUE                               ~ "CONCENTRATED"
    ), levels = c("EVEN","MODERATE","CONCENTRATED","HOTSPOT_ARTIFACT"))
  )

# ── FOREGROUND: coverage-passing taxa, Chlamydia + Pseudomonas removed ────────
fore_pairs <- s9 %>%
  filter(pass_depth_010x, pass_breadth_05) %>%      # coverage-passing only
  filter(genus != "Chlamydia") %>%                  # remove implausible
  filter(genus != "Pseudomonas") %>%                # remove kitome genus
  mutate(
    short_label = short_lab(species),
    auth_status = case_when(
      genome_authenticated == TRUE ~ "Damage + Coverage",
      TRUE                         ~ "Coverage-only"
    )
  )

label_points <- fore_pairs %>%
  group_by(genus, species, short_label, auth_status) %>%
  summarise(MeanCoverage   = mean(mean_depth, na.rm = TRUE),
            BreadthOfCover = mean(breadth,    na.rm = TRUE),
            n_samples = n_distinct(sample), .groups = "drop")

# ── palettes ─────────────────────────────────────────────────────────────────
taxa_labels  <- unique(label_points$short_label)
taxa_pal_raw <- c("#333745","#e63462","#fe5f55","#22676f","#e8a948",
                  "#f88970","#9bd2b2","#a6d0e7","#b5838d","#c7efcf","#eef5db")
taxa_pal  <- setNames(taxa_pal_raw[seq_along(taxa_labels)], taxa_labels)
flag_cols <- c("EVEN"="#2ECC71","MODERATE"="#F39C12",
               "CONCENTRATED"="#E74C3C","HOTSPOT_ARTIFACT"="#8E44AD")
auth_shapes <- c("Damage + Coverage"=21, "Coverage-only"=22)   # no kitome shape

all_fill_values <- c(flag_cols, taxa_pal)
all_fill_breaks <- c(taxa_labels, names(flag_cols))

# ── plot ─────────────────────────────────────────────────────────────────────
p_landscape <- ggplot() +
  geom_hline(yintercept = c(0.05,0.10,0.20,0.50), colour="grey88", linewidth=0.25) +
  geom_vline(xintercept = c(0.10,0.20), colour="grey88", linewidth=0.25, linetype="dotted") +
  
  geom_hline(yintercept = thresh_medium_breadth, colour="#D55E00", linewidth=0.6, linetype="dashed") +
  geom_vline(xintercept = thresh_medium_depth,   colour="#D55E00", linewidth=0.6, linetype="dashed") +
  geom_hline(yintercept = thresh_strict_breadth, colour="#0072B2", linewidth=0.6, linetype="dashed") +
  geom_vline(xintercept = thresh_strict_depth,   colour="#0072B2", linewidth=0.6, linetype="dashed") +
  
  annotate("text", x=0.011, y=thresh_medium_breadth+0.02, label="medium breadth",
           hjust=0, size=2.6, colour="#D55E00", fontface="italic") +
  annotate("text", x=thresh_medium_depth*1.05, y=0.97, label="medium depth",
           hjust=0, size=2.6, colour="#D55E00", fontface="italic", angle=90) +
  annotate("text", x=0.011, y=thresh_strict_breadth+0.02, label="strict breadth",
           hjust=0, size=2.6, colour="#0072B2", fontface="italic") +
  annotate("text", x=thresh_strict_depth*1.05, y=0.97, label="strict depth",
           hjust=0, size=2.6, colour="#0072B2", fontface="italic", angle=90) +
  
  geom_point(data=bg_data_plot,
             aes(x=mean_depth, y=breadth, fill=depth_breadth_flag),
             shape=21, colour="grey50", alpha=0.2, size=2) +
  
  geom_point(data=label_points,
             aes(x=MeanCoverage, y=BreadthOfCover, fill=short_label, shape=auth_status),
             colour="black", size=4, stroke=0.6) +
  
  scale_fill_manual(values=all_fill_values, breaks=all_fill_breaks, name=NULL) +
  scale_shape_manual(values=auth_shapes, name="Authentication") +
  scale_x_log10(breaks=c(0.01,0.05,0.1,0.5,1,5),
                labels=label_number(suffix="\u00d7", drop0trailing=TRUE)) +
  scale_y_continuous(labels=percent_format(accuracy=1), limits=c(0,1),
                     breaks=c(0,0.05,0.10,0.20,0.50,1.0)) +
  
  guides(
    fill  = guide_legend(title="Taxon / Evenness flag",
                         override.aes=list(shape=21, colour="black", size=3.5, alpha=1),
                         order=1, ncol=1),
    shape = guide_legend(title="Authentication",
                         override.aes=list(fill="grey70", colour="black", size=3.5), order=2)
  ) +
  theme_dmg +
  theme(legend.position="right", legend.box="vertical",
        legend.text=element_text(size=11, face="italic"),
        legend.title=element_text(size=11, face="bold"),
        axis.text.x = element_text(size=12),
        axis.text.y = element_text(size=12),
        axis.title.x = element_text(size=12),
        axis.title.y = element_text(size=12),
        legend.key.size=unit(0.6,"lines"), legend.spacing.y=unit(0.15,"cm")) +
  labs(x="Mean coverage depth (log scale)",
       y="Breadth of coverage (fraction of genome)")

save_panel(p_landscape,
           file.path("FigS_compMapping_coverage_landscape_top1"),
           w=5, h=4)

# environment colours (reuse your manuscript palette)
cols_env <- c(Marine = "#CD5C5C", Transient = "#71797E", Freshwater = "#4682B4")

# ── coverage-passing rows for the three genera ───────────────────────────────
s3_dat <- s9 %>%
  filter(pass_depth_010x, pass_breadth_05) %>%
  filter(genus %in% c("Synechococcus", "Sulfuriferula", "Cyanobium")) %>%
  mutate(profile = paste(sample, taxid))           # one curve per sample×taxid

# panel labels: n = number of profiles (sample × taxid pairs)
panel_n <- s3_dat %>%
  group_by(genus) %>%
  summarise(n_prof = n_distinct(profile), .groups = "drop") %>%
  mutate(panel = paste0(genus, " [n=", n_prof, "]"))

s3_dat <- s3_dat %>% left_join(select(panel_n, genus, panel), by = "genus")

# ── reshape to long: two positions per end ───────────────────────────────────
# 5′ C→T at pos1, pos2  |  3′ G→A at pos1, pos2
ct_long <- s3_dat %>%
  select(profile, genus, panel, EnvironmentCombined,
         pos1 = ct_5p_pos1, pos2 = ct_5p_pos2) %>%
  pivot_longer(c(pos1, pos2), names_to = "pos", values_to = "freq") %>%
  mutate(position = if_else(pos == "pos1", 1L, 2L), end = "5\u2032 C\u2192T")

ga_long <- s3_dat %>%
  select(profile, genus, panel, EnvironmentCombined,
         pos1 = ga_3p_pos1, pos2 = ga_3p_pos2) %>%
  pivot_longer(c(pos1, pos2), names_to = "pos", values_to = "freq") %>%
  mutate(position = if_else(pos == "pos1", 1L, 2L), end = "3\u2032 G\u2192A")

dmg_long <- bind_rows(ct_long, ga_long) %>%
  mutate(end = factor(end, levels = c("5\u2032 C\u2192T", "3\u2032 G\u2192A")))

# ── per-environment median per position (thick lines) ────────────────────────
med_long <- dmg_long %>%
  group_by(panel, end, EnvironmentCombined, position) %>%
  summarise(freq = median(freq, na.rm = TRUE), .groups = "drop")

# panel order: matches your current figure
panel_order <- c("Synechococcus", "Sulfuriferula", "Cyanobium")
lvl <- panel_n %>% arrange(match(genus, panel_order)) %>% pull(panel)
dmg_long <- mutate(dmg_long, panel = factor(panel, levels = lvl))
med_long <- mutate(med_long, panel = factor(panel, levels = lvl))

# ── plot ─────────────────────────────────────────────────────────────────────
p_decay <- ggplot() +
  geom_hline(yintercept = 0.05, linetype = "dashed",
             colour = "grey40", linewidth = 0.4) +
  
  # thin per-profile lines
  geom_line(data = dmg_long,
            aes(x = position, y = freq, group = profile,
                colour = EnvironmentCombined),
            alpha = 0.35, linewidth = 0.3) +
  
  # thick per-environment median
  geom_line(data = med_long,
            aes(x = position, y = freq, colour = EnvironmentCombined),
            linewidth = 1.1) +
  
  facet_grid(panel ~ end, switch = "y") +
  
  scale_colour_manual(values = cols_env, name = "Environment") +
  scale_x_continuous(breaks = c(1, 2),
                     labels = c("1", "2"),
                     expand = expansion(mult = c(0.08, 0.08))) +
  scale_y_continuous(labels = percent_format(accuracy = 1),
                     limits = c(0, NA),
                     expand = expansion(mult = c(0.02, 0.10))) +
  labs(
    x = "Position from read end (bp)",
    y = "Terminal substitution frequency"
  ) +
  theme_dmg +
  theme(
    strip.placement   = "outside",
    strip.background   = element_blank(),
    strip.text         = element_text(size = 10),
    panel.spacing      = unit(0.6, "lines"),
    legend.position    = "right",
    axis.text          = element_text(size = 10)
  )

save_panel(p_decay,
           file.path("FigS_compMapping_damage_decay_top1"),
           w = 6, h = 6)

