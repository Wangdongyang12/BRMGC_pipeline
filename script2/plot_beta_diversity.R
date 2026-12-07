#!/usr/bin/env Rscript
# Beta diversity: PCoA and NMDS (Bray-Curtis distance)
#   PCoA  + ANOSIM, with marginal density plots
#   NMDS  + ANOSIM + Adonis, with boxplots and stats panel

# --- auto-detect script directory ---
cmd_args <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", cmd_args, value = TRUE)
script_dir <- if (length(file_arg) > 0) dirname(sub("^--file=", "", file_arg)) else "."

DATA_DIR <- file.path(script_dir, "..", "data")
OUT_DIR  <- file.path(script_dir, "beta")
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

# --- packages ---
suppressPackageStartupMessages({
  library(tidyverse)
  library(vegan)
  library(ggforce)
  library(patchwork)
  library(gghalves)
  library(RColorBrewer)
})

#===============================================================================
# Load TPM matrix and metadata (once)
#===============================================================================
cat("Loading TPM matrix...\n")

files <- list.files(DATA_DIR, pattern = "\\.txt$", full.names = TRUE)
df <- NULL
for (i in seq_along(files)) {
  df1 <- read.table(files[i], header = TRUE, sep = "\t", check.names = FALSE)
  df <- if (i == 1) df1 else left_join(df, df1, by = "bin_name")
}
rm(df1)

df_tpm <- df %>% select(1, 5:28)
rm(df)

sample <- df_tpm %>% select(-1) %>% colnames()
group <- rep(c("24h", "6h"), each = 12)
metadata_tpm <- data.frame(sample = sample, group = group)

pro2 <- df_tpm %>% column_to_rownames(var = "bin_name")
distance <- vegdist(t(pro2), method = "bray")

cat(sprintf("  %d samples, %d MAGs\n", ncol(pro2), nrow(pro2)))

# --- common theme for ordination scatter plots ---
theme_ord <- theme_test() +
  theme(
    axis.title = element_text(size = rel(1.5), face = "bold"),
    axis.text = element_text(size = rel(1), face = "bold", colour = "black"),
    legend.title = element_text(size = rel(1.5), face = "bold", colour = "black"),
    legend.text = element_text(size = rel(1), face = "bold", colour = "black"),
    legend.box.margin = margin(t = 0.1, r = 5, b = 2, l = 3),
    legend.spacing.x = unit(0.1, "cm"),
    legend.key.width = unit(0.5, "cm"),
    legend.key.height = unit(0.5, "cm"),
    legend.background = element_blank(),
    legend.box.background = element_rect(colour = "black", linewidth = 0.5),
    legend.position = c(0.01, 0.999),
    legend.justification = c(0.0001, 1)
  )

#===============================================================================
# Part 1: PCoA
#===============================================================================
cat("Running PCoA...\n")

pcoa <- cmdscale(distance, k = 3, eig = TRUE)
eig <- pcoa$eig

plot_data <- data.frame(pcoa$point)[1:3] %>%
  setNames(c("PCoA1", "PCoA2", "PCoA3")) %>%
  cbind(metadata_tpm) %>%
  mutate(group = factor(group, levels = c("6h", "24h")))

# ANOSIM
ano <- vegan::anosim(distance, metadata_tpm$group)
anosim_label <- sprintf("ANOSIM: r=%s  P-value=%s",
                         round(ano$statistic, 3),
                         round(ano$signif, 3))

# main scatter
p_main <- plot_data %>%
  ggplot(aes(x = PCoA1, y = PCoA2)) +
  geom_point(aes(fill = group, shape = group), size = 5, alpha = 0.7) +
  scale_shape_manual(values = c(21, 22, 24)) +
  scale_fill_brewer(palette = "Set2") +
  geom_mark_ellipse(aes(col = group)) +
  scale_color_brewer(palette = "Set2") +
  xlab(paste0("PCoA 1 (", format(100 * eig[1] / sum(eig), digits = 4), "%)")) +
  ylab(paste0("PCoA 2 (", format(100 * eig[2] / sum(eig), digits = 4), "%)")) +
  labs(fill = "Group", shape = "Group") +
  guides(col = "none") +
  xlim(-0.3, 0.3) + ylim(-0.3, 0.3) +
  annotate("text", x = 0, y = 0.285, label = anosim_label) +
  theme_ord

# marginal density (PCoA1, top)
p_top <- plot_data %>%
  ggplot(aes(PCoA1)) +
  geom_density(aes(fill = group), col = "transparent", alpha = 0.2) +
  geom_histogram(aes(fill = group, col = group), alpha = 0.5) +
  scale_fill_brewer(palette = "Set2") +
  scale_color_brewer(palette = "Set2") +
  xlim(-0.3, 0.3) + ylim(0, 4.2) +
  theme_half_open() +
  guides(fill = "none", col = "none") +
  theme(axis.title.x = element_blank(), axis.text.x = element_blank(),
        axis.ticks.x = element_blank(), axis.line.x = element_blank(),
        axis.text.y = element_text(size = 8)) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.1)), breaks = c(0, 2, 4))

# marginal density (PCoA2, right)
p_right <- plot_data %>%
  ggplot(aes(PCoA2)) +
  geom_density(aes(fill = group), col = "transparent", alpha = 0.2) +
  geom_histogram(aes(fill = group, col = group),
                 breaks = seq(-0.3, 0.3, by = 0.03), alpha = 0.5) +
  scale_fill_brewer(palette = "Set2") +
  scale_color_brewer(palette = "Set2") +
  xlim(-0.3, 0.3) +
  theme_half_open() +
  guides(fill = "none", col = "none") +
  theme(axis.title.y = element_blank(), axis.text.y = element_blank(),
        axis.ticks.y = element_blank(), axis.line.y = element_blank(),
        axis.text.x = element_text(size = 8)) +
  coord_flip() +
  scale_y_continuous(expand = expansion(mult = c(0, 0.1)), breaks = c(0, 2, 4))

layout <- "
BBBB#
AAAAC
AAAAC
AAAAC
AAAAC
"
p_pcoa <- p_main + p_top + p_right +
  plot_layout(design = layout) &
  theme(plot.margin = margin(1, 1, 1, 1))

ggsave(file.path(OUT_DIR, "Fig1_pcoa_ANOSIM.pdf"),
       p_pcoa, width = 7.5, height = 6)
cat("  PCoA saved.\n")

#===============================================================================
# Part 2: NMDS
#===============================================================================
cat("Running NMDS...\n")

pro3 <- pro2[rowSums(pro2) > 0, ]
distance_nmds <- vegdist(t(pro3), method = "bray")
nmds <- metaMDS(distance_nmds, k = 2)
stress <- nmds$stress

df_nmds <- as.data.frame(nmds$points) %>%
  cbind(metadata_tpm) %>%
  mutate(group = factor(group, levels = c("6h", "24h")))

# ANOSIM + Adonis
ano_nmds <- vegan::anosim(distance_nmds, metadata_tpm$group)
anosim_nmds_label <- sprintf("Anosim: R=%s\nP-value:%s",
                              round(ano_nmds$statistic, 3),
                              round(ano_nmds$signif, 3))

ado <- vegan::adonis2(t(pro3) ~ group, data = metadata_tpm,
                       permutations = 999, method = "bray")
adonis_label <- sprintf("Adonis: R2=%s\nP-value=%s",
                        round(ado$R2[1], 3),
                        ado$`Pr(>F)`[1])

stats_label <- paste0("Stress: ", round(stress, 4), "\n",
                      anosim_nmds_label, "\n", adonis_label)

# main scatter
p_main_nmds <- df_nmds %>%
  ggplot(aes(x = MDS1, y = MDS2)) +
  geom_point(aes(fill = group, shape = group), size = 5, alpha = 0.7) +
  scale_shape_manual(values = c(21, 22, 24)) +
  scale_fill_brewer(palette = "Set2") +
  geom_mark_ellipse(aes(col = group)) +
  scale_color_brewer(palette = "Set2") +
  xlab("NMDS1") + ylab("NMDS2") +
  labs(fill = "Group", shape = "Group") +
  guides(col = "none") +
  xlim(-0.45, 0.5) + ylim(-0.5, 0.45) +
  theme_ord

# stats panel (top-right)
p_stats <- ggplot() +
  geom_text(aes(x = 0, y = 1.2), label = stats_label, size = 4) +
  theme_test() +
  theme(panel.background = element_rect(fill = "white", colour = "black"),
        axis.title = element_blank(), axis.ticks = element_blank(),
        axis.text = element_blank(), plot.title = element_blank(),
        legend.position = "none")

# MDS1 boxplot (top)
p_mds1_box <- df_nmds %>%
  ggplot(aes(x = group, y = MDS1)) +
  geom_boxplot(aes(col = group)) +
  geom_jitter(shape = 21, aes(fill = group), size = 4) +
  scale_color_brewer(palette = "Set2") +
  scale_fill_brewer(palette = "Set2") +
  theme_test() +
  coord_flip() +
  guides(col = "none", fill = "none") +
  theme(axis.title = element_blank(), axis.line.x = element_blank(),
        axis.ticks = element_blank(), axis.text = element_blank())

# MDS2 boxplot (right)
p_mds2_box <- df_nmds %>%
  ggplot(aes(x = group, y = MDS2)) +
  geom_boxplot(aes(col = group)) +
  geom_jitter(shape = 21, aes(fill = group), size = 4) +
  scale_color_brewer(palette = "Set2") +
  scale_fill_brewer(palette = "Set2") +
  theme_test() +
  guides(col = "none", fill = "none") +
  theme(axis.title = element_blank(), axis.line.x = element_blank(),
        axis.ticks = element_blank(), axis.text = element_blank())

layout_nmds <- "
BBBBD
AAAAC
AAAAC
AAAAC
AAAAC
"
p_nmds <- p_main_nmds + p_mds1_box + p_mds2_box + p_stats +
  plot_layout(design = layout_nmds) &
  theme(plot.margin = margin(1, 1, 1, 1))

ggsave(file.path(OUT_DIR, "Fig2_NMDS.pdf"),
       p_nmds, width = 7.5, height = 6)
cat("  NMDS saved.\n")

cat("Done. Figures saved to", OUT_DIR, "\n")
sessionInfo()
