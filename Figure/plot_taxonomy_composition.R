#!/usr/bin/env Rscript
# Taxonomic composition: Sankey diagram and unassigned rate barplots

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
  library(RColorBrewer)
  library(ggalluvial)
  library(ggrepel)
  library(patchwork)
})

# --- custom taxonomic level order for Sankey factor sorting ---
tax_order <- c(
  "Archaea", "Bacteria",
  "Thermoplasmatota", "Methanobacteriota", "Halobacteriota",
  "Thermoplasmata", "Methanobacteria", "Methanomicrobia",
  "Bacillota_ALL", "Bacteroidota", "Verrucomicrobiota", "Spirochaetota",
  "Pseudomonadota", "Fibrobacterota", "Patescibacteria", "Elusimicrobiota",
  "Actinomycetota", "Desulfobacterota", "Planctomycetota", "UBP6", "UBA3054",
  "Cyanobacteriota", "Synergistota", "Myxococcota", "Campylobacterota",
  "Eremiobacterota", "Armatimonadota", "Chloroflexota", "Riflebacteria",
  "Bdellovibrionota", "JAGOEH01", "T1SED10-198M", "Thermotogota", "UBA8481",
  "Bacteroidia", "Clostridia", "Bacilli_A", "Spirochaetia", "Kiritimatiellia",
  "Negativicutes", "Lentisphaeria", "Alphaproteobacteria", "Fibrobacteria",
  "Gammaproteobacteria", "Saccharimonadia", "Elusimicrobia", "Desulfovibrionia",
  "Planctomycetia", "UBA1177", "Vampirovibrionia", "Coriobacteriia", "Synergistia",
  "Endomicrobiia", "JAEDAM01", "Actinomycetes", "Bacilli", "Verrucomicrobiae",
  "Bradymonadia", "Campylobacteria", "Dehalobacteriia", "CADAWZ01", "UBA5829",
  "Anaerolineae", "GWE2-31-10", "Desulfuromonadia", "Ozemobacteria", "Xenobia",
  "Bacteriovoracia", "Dehalococcoidia", "Kapaibacteriia", "Oligoflexia",
  "Thermotogae", "Unassigned"
) %>% unique()

#===============================================================================
# Part 1: Sankey diagram (Kingdom - Phylum - Class)
#===============================================================================
cat("Plotting Sankey diagram...\n")

all_tax <- read.table(file.path(DATA_DIR, "all_tax.txt"),
                      header = TRUE, sep = "\t", check.names = FALSE)

# merge all Bacillota sub-phyla into one group
all_tax$Phylum <- all_tax$Phylum %>%
  gsub("Bacillota_.*", "Bacillota_ALL", .) %>%
  gsub("Bacillota$", "Bacillota_ALL", .)

sankey_df <- all_tax %>%
  select(Kingdom, Phylum, Class) %>%
  to_lodes_form(axes = 1:3, id = "value") %>%
  mutate(stratum = factor(stratum, levels = tax_order))

# 100 colors interpolated from Set3
set3_100 <- colorRampPalette(brewer.pal(12, "Set3"))(100)
set.seed(42)
set3_shuffled <- sample(set3_100)

p_sankey <- ggplot(sankey_df,
                    aes(x = x, fill = stratum, label = stratum,
                        stratum = stratum, alluvium = value)) +
  geom_flow(width = 0.3, curve_type = "sine", alpha = 0.5,
            color = "white", size = 0.1) +
  geom_stratum(width = 0.28) +
  geom_text_repel(stat = "stratum", size = 3, color = "black") +
  scale_fill_manual(values = set3_shuffled) +
  theme_void() +
  theme(legend.position = "none")

ggsave(file.path(OUT_DIR, "Fig1_taxonomy_sankey.pdf"),
       p_sankey, width = 9.93, height = 9.32)

#===============================================================================
# Part 2: Unassigned rate barplots (by taxonomic rank)
#===============================================================================

#' Plot unassigned rate for Archaea and Bacteria side by side
#' @param df data frame with columns: K, tax, total, unassigned
#' @param archaea_color fill color for Archaea panel
#' @param bacteria_color fill color for Bacteria panel
#' @return patchwork object
plot_unassigned <- function(df, archaea_color = "#CCEBC5", bacteria_color = "#DECBE4") {
  tax_levels <- df %>% pull(tax) %>% unique() %>% rev()

  theme_common <- theme_classic() +
    theme(
      axis.title.x = element_blank(),
      axis.title = element_text(size = rel(1.5), face = "bold"),
      axis.text = element_text(size = rel(1), face = "bold", colour = "black"),
      legend.title = element_text(size = rel(1.5), face = "bold", colour = "black"),
      legend.text = element_text(size = rel(1), face = "bold", colour = "black")
    )

  p_archaea <- df %>%
    mutate(anno = total - unassigned, map = 100 * anno / total) %>%
    filter(K == "Archaea", tax != "Kingdom") %>%
    mutate(tax = factor(tax, levels = tax_levels)) %>%
    ggplot(aes(x = tax, y = map)) +
    geom_col(fill = archaea_color) +
    coord_flip() +
    scale_x_discrete(position = "top") +
    scale_y_reverse() +
    labs(x = "") +
    theme_common

  p_bacteria <- df %>%
    mutate(anno = total - unassigned, map = 100 * anno / total) %>%
    filter(K == "Bacteria", tax != "Kingdom") %>%
    mutate(tax = factor(tax, levels = tax_levels)) %>%
    ggplot(aes(x = tax, y = map)) +
    geom_col(fill = bacteria_color) +
    coord_flip() +
    labs(x = "") +
    theme_common

  p_archaea + p_bacteria
}

# --- 14941 MAGs (all) ---
cat("Plotting unassigned rate (14941 MAGs)...\n")
unassigned_14941 <- read.table(file.path(DATA_DIR, "Unassigned.txt"),
                                header = TRUE, sep = "\t", check.names = FALSE)
p_14941 <- plot_unassigned(unassigned_14941)
ggsave(file.path(OUT_DIR, "Fig2_unassigned_14941.pdf"),
       p_14941, width = 12.45, height = 4.15)

# --- 6462 MAGs (dRep95 dereplicated) ---
cat("Plotting unassigned rate (6462 MAGs, dRep95)...\n")
unassigned_6462 <- read.table(file.path(DATA_DIR, "drep95_nassigned.txt"),
                               header = TRUE, sep = "\t", check.names = FALSE)
p_6462 <- plot_unassigned(unassigned_6462)
ggsave(file.path(OUT_DIR, "Fig3_unassigned_6462.pdf"),
       p_6462, width = 12.45, height = 4.15)

cat("Done. Figures saved to", OUT_DIR, "\n")
sessionInfo()
