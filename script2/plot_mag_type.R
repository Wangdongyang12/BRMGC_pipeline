#!/usr/bin/env Rscript
# MAG quality classification (MIMAG standards) and visualization

# --- auto-detect script directory ---
cmd_args <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", cmd_args, value = TRUE)
script_dir <- if (length(file_arg) > 0) dirname(sub("^--file=", "", file_arg)) else "."

# --- config ---
DATA_DIR <- file.path(script_dir, "..", "data")
OUT_DIR  <- script_dir

# --- packages ---
suppressPackageStartupMessages({
  library(tidyverse)
  library(patchwork)
  library(ggrepel)
  library(gghalves)
  library(ggsci)
  library(cowplot)
  library(RColorBrewer)
  library(aplot)
})

# --- helpers ---
read_tsv_safe <- function(file, ...) {
  read.table(file, header = TRUE, sep = "\t", check.names = FALSE, ...)
}

# --- load data ---
cat("Loading data...\n")
sum_tax <- read_tsv_safe(file.path(DATA_DIR, "sum_tax_7_2.tsv"))
quality <- read_tsv_safe(file.path(DATA_DIR, "quality_report.tsv"))
rRNA    <- read.table(file.path(DATA_DIR, "rRNA_summary.txt"), header = TRUE)
tRNA    <- read.table(file.path(DATA_DIR, "tRNA.summary.txt"), header = TRUE)

name <- sum_tax %>% pull(bin_name)
quality <- quality %>%
  filter(Name %in% name) %>%
  select(Name, Completeness, Contamination, Contig_N50, Genome_Size)

rRNA <- rRNA %>% filter(bin_name %in% name)
tRNA <- tRNA %>% filter(id %in% name)

# --- MIMAG quality classification ---
# Near-complete: >=90% completeness, <=5% contamination, full rRNA (5S/16S/23S), >=18 tRNA
# High-quality: >=80% completeness, <=10% contamination, quality score >=50 (completeness - 5*contamination)
# Medium-quality: >=50% completeness, <=10% contamination

rRNA_name <- rRNA %>%
  filter(rRNA_5S > 0, rRNA_16S > 0, rRNA_23S > 0) %>%
  pull(bin_name)

tRNA_name <- tRNA %>% filter(tRNA >= 18) %>% pull(id)

data <- quality %>%
  mutate(rRNA = if_else(Name %in% rRNA_name, "True", "False"),
         tRNA = if_else(Name %in% tRNA_name, "True", "False"))

nc_name <- data %>%
  filter(Completeness >= 90, Contamination <= 5, rRNA == "True", tRNA == "True") %>%
  pull(Name)

hq_name <- data %>%
  filter(!Name %in% nc_name, Completeness >= 80, Contamination <= 10) %>%
  mutate(score = Completeness - 5 * Contamination) %>%
  filter(score >= 50) %>%
  pull(Name)

data_sum <- data %>%
  mutate(type = case_when(
    Name %in% nc_name ~ "Near_complete",
    Name %in% hq_name ~ "High_quality",
    TRUE ~ "Medium_quality"
  )) %>%
  mutate(type = factor(type, levels = c("Near_complete", "High_quality", "Medium_quality")))

cat(sprintf("Near-complete: %d | High-quality: %d | Medium-quality: %d\n",
            sum(data_sum$type == "Near_complete"),
            sum(data_sum$type == "High_quality"),
            sum(data_sum$type == "Medium_quality")))

color_q <- c("#83B2D2", "#FDB461", "#8DD3C7")

# --- Fig 1: Completeness vs Contamination with marginal histograms ---
cat("Plotting completeness vs contamination...\n")

a1 <- data_sum %>% filter(type == "Near_complete")
a2 <- data_sum %>% filter(type == "High_quality")
a3 <- data_sum %>% filter(type == "Medium_quality")

p_main <- data_sum %>%
  ggplot(aes(x = Completeness, y = Contamination)) +
  geom_point(data = a3, shape = 21, fill = "#8DD3C7", col = "#8DD3C7", alpha = 0.8, size = 0.8) +
  geom_point(data = a2, shape = 21, fill = "#FDB461", col = "#FDB461", alpha = 0.8, size = 0.8) +
  geom_point(data = a1, shape = 21, fill = "#83B2D2", col = "#83B2D2", alpha = 0.8, size = 0.8) +
  scale_fill_manual(values = color_q) +
  theme_bw() +
  guides(fill = "none") +
  labs(x = "Completeness (%)", y = "Contamination (%)") +
  theme(axis.title = element_text(size = 18),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank())

p_top <- data_sum %>%
  ggplot(aes(x = Completeness)) +
  geom_histogram(aes(fill = type), breaks = seq(50, 100, by = 0.5), col = "black") +
  theme_classic() +
  theme(axis.text.x = element_blank(), axis.title.x = element_blank(),
        axis.ticks.x = element_blank(), axis.line.x = element_blank(),
        axis.title.y = element_text(size = 12)) +
  scale_fill_manual(values = color_q) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.1))) +
  guides(fill = "none") +
  ylab("Number of MAGs")

p_right <- data_sum %>%
  ggplot(aes(x = Contamination)) +
  geom_histogram(aes(fill = type), breaks = seq(0, 10, by = 0.1), col = "black") +
  coord_flip() +
  theme_classic() +
  theme(axis.text.y = element_blank(), axis.title.y = element_blank(),
        axis.ticks.y = element_blank(), axis.line.y = element_blank(),
        axis.title.x = element_text(size = 12)) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.1))) +
  scale_fill_manual(values = color_q) +
  guides(fill = "none") +
  ylab("Number of MAGs")

layout <- "
BBBB#
AAAAC
AAAAC
AAAAC
AAAAC
"
p_comb <- p_main + p_top + p_right +
  plot_layout(design = layout) &
  theme(plot.margin = margin(1, 1, 1, 1))

ggsave(file.path(OUT_DIR, "Fig1_completeness_contamination.pdf"),
       p_comb, width = 10, height = 9)

# --- Fig 2: Pie chart of quality tiers ---
cat("Plotting quality tier pie chart...\n")

data_pie <- data_sum %>%
  pull(type) %>%
  table() %>%
  as.data.frame()
colnames(data_pie) <- c("type", "num")
data_pie <- data_pie %>%
  mutate(type = factor(type, levels = rev(c("Near_complete", "High_quality", "Medium_quality")))) %>%
  mutate(cumsum = cumsum(num) - 0.5 * num)

p_pie <- data_pie %>%
  ggplot(aes(x = 1, y = num)) +
  geom_col(aes(fill = type), col = "white", linewidth = 1) +
  coord_polar(theta = "y") +
  theme_void() +
  scale_fill_manual(values = color_q) +
  geom_text_repel(aes(y = cumsum, label = paste0(type, "\n", num, " MAGs")), size = 5) +
  guides(fill = "none")

ggsave(file.path(OUT_DIR, "Fig2_quality_tiers_pie.pdf"), p_pie)

# --- Fig 3: Genome size distribution ---
cat("Plotting genome size distribution...\n")

data_sum2 <- data_sum %>%
  mutate(Contig_N50 = Contig_N50 / 1000,
         Genome_Size = Genome_Size / 1000000)

data_box <- rbind(data_sum2, data_sum2 %>% mutate(type = "all"))
type_lvls <- c("Medium_quality", "High_quality", "Near_complete", "all")
color_box <- c("#8DD3C7", "#FDB461", "#83B2D2", "grey95")
data_box <- data_box %>% mutate(type = factor(type, levels = type_lvls))

p_gsize <- data_box %>%
  ggplot(aes(x = type, y = Genome_Size)) +
  geom_half_violin(side = "r", aes(fill = type), position = position_nudge(x = 0.17)) +
  ylim(0, 6.5) +
  geom_boxplot(width = 0.1, position = position_nudge(x = 0.17)) +
  geom_jitter(width = 0.1, size = 0.1, alpha = 0.1, shape = 21) +
  coord_flip() +
  scale_fill_manual(values = color_box) +
  guides(fill = "none") +
  theme_half_open() +
  scale_x_discrete(labels = c("all" = "ALL")) +
  labs(x = "Genome quality", y = "Genome size (Mbp)")

ggsave(file.path(OUT_DIR, "Fig3_genome_size.pdf"), p_gsize, width = 8, height = 5)

# --- Fig 4: Contig N50 distribution ---
cat("Plotting N50 distribution...\n")

p_n50 <- data_box %>%
  ggplot(aes(x = type, y = Contig_N50)) +
  geom_boxplot(aes(fill = type)) +
  scale_y_log10() +
  theme_half_open() +
  scale_x_discrete(labels = c(
    "all" = "ALL",
    "Near_complete" = "Near\ncomplete",
    "High_quality" = "High\nquality",
    "Medium_quality" = "Medium\nquality"
  )) +
  labs(x = "Genome quality", y = "N50 length (Kbp)") +
  scale_fill_manual(values = color_box) +
  theme(axis.text.x = element_text(angle = 45, vjust = 0.8)) +
  guides(fill = "none")

ggsave(file.path(OUT_DIR, "Fig4_N50_length.pdf"), p_n50, width = 6, height = 5)

cat("Done. Figures saved to", OUT_DIR, "\n")
sessionInfo()
