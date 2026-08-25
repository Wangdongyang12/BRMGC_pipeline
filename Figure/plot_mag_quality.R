#!/usr/bin/env Rscript
# Water buffalo gut microbiome: MAG quality and novelty visualization

# --- auto-detect script directory ---
cmd_args <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", cmd_args, value = TRUE)
script_dir <- if (length(file_arg) > 0) dirname(sub("^--file=", "", file_arg)) else "."

# --- config ---
DATA_DIR  <- file.path(script_dir, "..", "data")
OUT_DIR   <- script_dir
SEED      <- 20241101
N_TOTAL   <- 14941
N_NOVEL   <- 3307

# --- packages ---
suppressPackageStartupMessages({
  library(tidyverse)
  library(RColorBrewer)
  library(cowplot)
  library(scales)
})

# --- helpers ---
read_tsv_safe <- function(file, ...) {
  read.table(file, header = TRUE, sep = "\t", check.names = FALSE, ...)
}

plot_ani_af <- function(df) {
  df %>%
    mutate(Source = factor(Source, levels = c("gtdbtk", "genbank", "caoshidongwu"))) %>%
    ggplot(aes(x = ani, y = AF * 100)) +
    geom_point(data = . %>% filter(group == "data2"),
               aes(shape = Source), fill = "#377EB8", size = 1.2) +
    geom_point(data = . %>% filter(group == "data3"),
               aes(shape = Source), fill = "#E41A1C", col = "#E41A1C", size = 0.3) +
    geom_point(data = . %>% filter(group == "data4"),
               aes(shape = Source), fill = "#FC8D62", size = 0.6) +
    geom_hline(yintercept = 65, linetype = "dashed", linewidth = 1.2) +
    geom_vline(xintercept = c(99, 95), linetype = "dashed", linewidth = 1.2) +
    labs(x = "Average nucleotide identity (%)", y = "Aligned fraction (%)", shape = "Source") +
    scale_y_continuous(expand = c(0, 0)) +
    scale_shape_manual(values = c(21, 22, 24),
                       labels = c("GTDB-TK", "GenBank", "Herbivorous MAGs")) +
    theme_test() +
    guides(shape = guide_legend(override.aes = list(fill = "black", size = 5)))
}

plot_ani_af_grouped <- function(df) {
  df %>%
    mutate(Source = factor(Source, levels = c("gtdbtk", "genbank", "caoshidongwu"))) %>%
    ggplot(aes(x = ani, y = AF * 100)) +
    geom_point(aes(shape = Source, fill = group, size = group2, col = group)) +
    geom_hline(yintercept = 65, linetype = "dashed", linewidth = 1.2) +
    geom_vline(xintercept = c(99, 95), linetype = "dashed", linewidth = 1.2) +
    labs(x = "Average nucleotide identity (%)", y = "Aligned fraction (%)",
         shape = "Source", fill = "ANI and AF") +
    scale_y_continuous(expand = c(0, 0)) +
    scale_shape_manual(values = c(21, 22, 24),
                       labels = c("GTDB-TK", "GenBank", "Herbivorous MAGs")) +
    scale_fill_manual(values = c("#E41A1C", "grey70", "#377EB8"),
                      labels = c("ANI<95% | AF<65%", "ANI>=95% & AF>=65%", "ANI>=99% & AF>=65%")) +
    scale_color_manual(values = c("#E41A1C", "grey70", "#377EB8")) +
    scale_size_manual(values = c(1, 0.3, 0.45), labels = c("", "", "")) +
    guides(size = "none", color = "none",
           shape = guide_legend(override.aes = list(fill = "black", size = 5)),
           fill = guide_legend(override.aes = list(shape = 21, size = 5))) +
    theme_test() +
    theme(axis.title = element_text(size = 20))
}

plot_completeness_ani <- function(df, n_mag) {
  df %>%
    ggplot(aes(x = sample, y = Completeness)) +
    geom_point(shape = 21, col = "#D9D9D9", alpha = 0.5) +
    geom_point(aes(y = ani, size = size), fill = "#B2DF8A", color = "#B2DF8A", shape = 21) +
    scale_size_manual(values = c(0.7, 1.3), labels = c("Completeness", "ANI")) +
    guides(size = guide_legend(override.aes = list(
      fill = c("transparent", "#B2DF8A"), col = c("#D9D9D9", "#B2DF8A"), size = 8))) +
    labs(title = "Completeness or ANI with MAGs",
         x = paste0("MAGs (", n_mag, ")"),
         y = "Completeness or ANI (%)", size = "") +
    scale_y_continuous(expand = c(0, 0)) +
    theme_test() +
    theme(legend.text = element_text(size = 8),
          axis.text.x = element_blank(), axis.ticks.x = element_blank(),
          plot.title = element_text(face = "bold", size = 18, hjust = 0.5),
          axis.title.x = element_text(size = 16), axis.title.y = element_text(size = 16))
}

plot_contamination_ani <- function(df, n_mag) {
  df %>%
    ggplot(aes(x = sample, y = Contamination)) +
    geom_point(shape = 21, color = "#D9D9D9", alpha = 0.5) +
    geom_point(aes(y = rescale(ani, c(0, 10)), size = size),
               fill = "#8DA0CB", color = "#8DA0CB", shape = 21) +
    scale_size_manual(values = c(0.7, 1.3), labels = c("Contamination", "ANI")) +
    scale_y_continuous("Contamination (%)",
      sec.axis = sec_axis(~ rescale(., to = c(74, 100), from = c(0, 10)), name = "ANI (%)"),
      expand = c(0, 0)) +
    labs(x = paste0("MAGs (", n_mag, ")"), title = "Contamination or ANI with MAGs", size = "") +
    theme_test() +
    theme(legend.text = element_text(size = 8),
          axis.text.x = element_blank(), axis.ticks.x = element_blank(),
          plot.title = element_text(face = "bold", size = 18, hjust = 0.5),
          axis.title.x = element_text(size = 16), axis.title.y = element_text(size = 16)) +
    guides(size = guide_legend(override.aes = list(
      fill = c("transparent", "#8DA0CB"), col = c("#D9D9D9", "#8DA0CB"), size = 8)))
}

plot_quality_vs_ani <- function(df, x_var, x_lab, fill_color) {
  df %>%
    ggplot(aes(x = .data[[x_var]], y = ani)) +
    geom_point(aes(size = size), shape = 21, fill = fill_color, col = fill_color) +
    scale_size_manual(values = c(0.9, 1.3), labels = c("Completeness", "ANI")) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.01))) +
    scale_x_continuous(expand = expansion(mult = c(0, 0.01))) +
    theme_test() +
    labs(title = "Completeness or ANI with MAGs", x = x_lab, y = "ANI (%)", size = "") +
    guides(size = "none") +
    theme(plot.title = element_text(face = "bold", size = 18, hjust = 0.5),
          axis.title.x = element_text(size = 16), axis.title.y = element_text(size = 16))
}

# --- load data ---
cat("Loading data...\n")
sum_tax <- read_tsv_safe(file.path(DATA_DIR, "sum_tax_7_2.tsv"))
quality <- read_tsv_safe(file.path(DATA_DIR, "quality_report.tsv"))
result  <- read_tsv_safe(file.path(DATA_DIR, "8336_all_ANI_AF.txt"))

# --- merge mapped + unmapped MAGs ---
id_mapped <- result %>% pull(query)

result_unmapped <- sum_tax %>%
  filter(!bin_name %in% id_mapped) %>%
  mutate(ani = 100, AF = 1, Source = "caoshidongwu") %>%
  select(bin_name, ani, AF, Source) %>%
  rename(query = bin_name)

result_all <- rbind(result, result_unmapped)

# --- novelty grouping (ANI>=95% & AF>65%) ---
data_known <- result_all %>% filter(ani >= 95 & AF * 100 > 65)

data_high_ani <- data_known %>% filter(ani > 99)  %>% mutate(group = "data3")
data_mid_ani  <- data_known %>% filter(ani <= 99) %>% mutate(group = "data4")
data_novel    <- result %>% filter(!(query %in% data_known$query)) %>% mutate(group = "data2")

data_grouped <- rbind(data_high_ani, data_mid_ani, data_novel) %>% mutate(group2 = group)

# --- merge quality ---
result_quality <- left_join(result_all, quality, by = c("query" = "Name"))

# --- plots ---
cat("Generating figures...\n")

p1 <- plot_ani_af(data_grouped)
ggsave(file.path(OUT_DIR, "Fig1_ani_af_scatter.pdf"), p1, width = 10.15, height = 8.03)

p2 <- plot_ani_af_grouped(data_grouped)
ggsave(file.path(OUT_DIR, "Fig2_ani_af_grouped.pdf"), p2, width = 10.15, height = 8.03)

set.seed(SEED)
data_total_sampled <- result_quality %>%
  sample_n(N_TOTAL, replace = FALSE) %>%
  rownames_to_column(var = "sample") %>%
  mutate(size = if_else(ani >= 95, "a", "b"))

p3 <- plot_completeness_ani(data_total_sampled, N_TOTAL)
ggsave(file.path(OUT_DIR, "Fig3_completeness_ani_all.pdf"), p3, width = 8.80, height = 6.89)

p4 <- plot_contamination_ani(data_total_sampled, N_TOTAL)
ggsave(file.path(OUT_DIR, "Fig4_contamination_ani_all.pdf"), p4, width = 8.80, height = 6.89)

p5 <- plot_quality_vs_ani(data_total_sampled, "Completeness", "Completeness (%)", "#B2DF8A")
ggsave(file.path(OUT_DIR, "Fig5_completeness_vs_ani.pdf"), p5, width = 7.17, height = 6.89)

p6 <- plot_quality_vs_ani(data_total_sampled, "Contamination", "Contamination (%)", "#8DA0CB")
ggsave(file.path(OUT_DIR, "Fig6_contamination_vs_ani.pdf"), p6, width = 7.17, height = 6.89)

# novel MAGs subset
novel_names <- data_novel %>% pull(query)
data_novel_quality <- result_quality %>% filter(query %in% novel_names)

set.seed(SEED)
data_novel_sampled <- data_novel_quality %>%
  select(-sample) %>%
  sample_n(N_NOVEL, replace = FALSE) %>%
  rownames_to_column(var = "sample") %>%
  mutate(size = if_else(ani >= 95, "a", "b"))

p7 <- plot_completeness_ani(data_novel_sampled, N_NOVEL)
ggsave(file.path(OUT_DIR, "Fig7_completeness_ani_novel.pdf"), p7, width = 7.17, height = 6.89)

p8 <- plot_contamination_ani(data_novel_sampled, N_NOVEL)
ggsave(file.path(OUT_DIR, "Fig8_contamination_ani_novel.pdf"), p8, width = 7.17, height = 6.89)

cat("Done. Figures saved to", OUT_DIR, "\n")
sessionInfo()
