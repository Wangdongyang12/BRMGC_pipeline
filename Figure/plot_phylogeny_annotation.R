#!/usr/bin/env Rscript
# Phylogenetic tree of MAGs with multi-layer taxonomic and quality annotations
#
# Note: This script uses a modified ggtree (geom_hilight with to.bottom support).
# Install once before running:
#   install.packages("path/to/ggtree.tar.gz", repos = NULL, type = "source")

# --- auto-detect script directory ---
cmd_args <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", cmd_args, value = TRUE)
script_dir <- if (length(file_arg) > 0) dirname(sub("^--file=", "", file_arg)) else "."

# --- config ---
DATA_DIR <- file.path(script_dir, "..", "data")
OUT_DIR  <- script_dir

# --- packages ---
suppressPackageStartupMessages({
  library(ggtree)
  library(tidyverse)
  library(ggtreeExtra)
  library(RColorBrewer)
  library(ggnewscale)
})

# --- color palette (50 colors for taxonomic layers) ---
color <- colorRampPalette(c(
  brewer.pal(10, "Set3"),
  brewer.pal(8, "Set2"),
  brewer.pal(8, "Pastel2")
))(50)

# --- load tree ---
cat("Loading phylogenetic tree...\n")
tree <- read.tree(file.path(DATA_DIR, "faa.tre.treefile"))
p <- ggtree(tree, layout = "fan", size = 0.3, open.angle = 90)

tip_name <- p$data %>% filter(isTip == TRUE) %>% pull(label)
cat(sprintf("Number of tips: %d\n", length(tip_name)))

# --- load and filter metadata ---
sum_tax <- read.table(file.path(DATA_DIR, "sum_tax_7_2.tsv"),
                      header = TRUE, sep = "\t", check.names = FALSE) %>%
  filter(bin_name %in% tip_name)

tRNA <- read.table(file.path(DATA_DIR, "tRNA.summary.txt"), header = TRUE) %>%
  filter(id %in% tip_name)

rRNA <- read.table(file.path(DATA_DIR, "rRNA_summary.txt"), header = TRUE) %>%
  filter(bin_name %in% tip_name)

self <- read.table(file.path(DATA_DIR, "self_3834.txt"), header = FALSE)
self_names <- self %>% pull(V1)

# --- helper: keep top N taxa, group rest as "Other" ---
top_n_factor <- function(df, tax_col, n = 9) {
  top <- df %>% pull({{tax_col}}) %>% table() %>%
    sort(decreasing = TRUE) %>% names() %>% .[1:n]
  df %>%
    mutate(value = if_else({{tax_col}} %in% top, {{tax_col}}, "Other")) %>%
    mutate(value = factor(value, levels = c(top, "Other"))) %>%
    select(bin_name, value)
}

# --- Kingdom layer (tip points) ---
kingdom <- sum_tax %>% select(bin_name, Kingdom)
p <- p %<+% kingdom
data_k <- p$data %>% as.data.frame() %>% filter(isTip == TRUE)

# --- Phylum layer (clade highlight, top 9 + Other) ---
phylum <- top_n_factor(sum_tax, Phylum)
data_phylum <- p$data %>%
  as.data.frame() %>%
  filter(isTip == TRUE) %>%
  left_join(phylum, by = c("label" = "bin_name"))

p <- p +
  new_scale_fill() +
  geom_hilight(data = data_phylum, extendto = 1, to.bottom = TRUE,
               mapping = aes(node = node, fill = Phylum, col = Phylum), alpha = 1) +
  scale_fill_brewer(palette = "Set3") +
  scale_color_brewer(palette = "Set3") +
  guides(color = "none",
         fill = guide_legend(ncol = 2, override.aes = list(size = 5)))

# --- Kingdom tip points ---
p <- p +
  new_scale_fill() + new_scale_color() +
  geom_point(data = data_k, mapping = aes(x = x, y = y, fill = Kingdom, color = Kingdom),
             size = 0.2, shape = 21) +
  scale_fill_brewer(palette = "Set1") +
  scale_color_brewer(palette = "Set1") +
  guides(color = "none",
         fill = guide_legend(ncol = 2, override.aes = list(size = 5)))

# --- taxonomic heatmap layers (Class / Order / Family / Genus / Species) ---
tax_layers <- list(
  list(name = "Class",   col = sym("Class"),   colors = color[11:20]),
  list(name = "Order",   col = sym("Order"),   colors = color[21:30]),
  list(name = "Family",  col = sym("Family"),  colors = color[31:40]),
  list(name = "Genus",   col = sym("Genus"),   colors = color[41:50]),
  list(name = "Species", col = sym("Species"), colors = c(brewer.pal(9, "Paired"), "grey50"))
)

for (layer in tax_layers) {
  df <- top_n_factor(sum_tax, !!layer$col)
  p <- p +
    new_scale_fill() +
    geom_fruit(data = df, geom = geom_tile,
               aes(y = bin_name, fill = value), width = 0.05, offset = 0.06,
               axis.params = list(axis = "x", text = layer$name, line.color = "white",
                                   text.size = 3, text.angle = -90, vjust = 0.5, hjust = -0.2)) +
    scale_fill_manual(values = layer$colors) +
    labs(fill = layer$name) +
    guides(fill = guide_legend(ncol = 2, override.aes = list(size = 5)))
}

# --- tRNA layer (>=18 marked) ---
tRNA_layer <- tRNA %>% mutate(value = if_else(tRNA >= 18, ">=18", "<18"))
p <- p +
  new_scale_fill() +
  geom_fruit(data = tRNA_layer, geom = geom_tile,
             aes(y = id, fill = value), width = 0.05, offset = 0.06,
             axis.params = list(axis = "x", text = "tRNA", line.color = "white",
                                 text.size = 3, text.angle = -90, vjust = 0.5, hjust = -0.2)) +
  scale_fill_manual(values = c("#FEB24C", "transparent")) +
  labs(fill = "tRNA") +
  guides(fill = guide_legend(ncol = 2, override.aes = list(size = 5, col = "black")))

# --- rRNA layer (full set: 5S + 16S + 23S) ---
rRNA_layer <- rRNA %>%
  mutate(value = if_else(rRNA_5S > 0 & rRNA_16S > 0 & rRNA_23S > 0, "Full", "Partial"))
p <- p +
  new_scale_fill() +
  geom_fruit(data = rRNA_layer, geom = geom_tile,
             aes(y = bin_name, fill = value), width = 0.05, offset = 0.06,
             axis.params = list(axis = "x", text = "rRNA", line.color = "white",
                                 text.size = 3, text.angle = -90, vjust = 0.5, hjust = -0.2)) +
  scale_fill_manual(values = c("transparent", "#A6D854")) +
  labs(fill = "rRNA") +
  guides(fill = guide_legend(ncol = 2, override.aes = list(size = 5, col = "black")))

# --- Source layer (Self vs Public) ---
source_layer <- data_k %>%
  mutate(value = if_else(label %in% self_names, "Self", "Public")) %>%
  select(label, value)
p <- p +
  new_scale_fill() +
  geom_fruit(data = source_layer, geom = geom_tile,
             aes(y = label, fill = value), width = 0.05, offset = 0.06,
             axis.params = list(axis = "x", text = "From", line.color = "white",
                                 text.size = 3, text.angle = -90, vjust = 0.5, hjust = -0.2)) +
  scale_fill_manual(values = c("transparent", "#BEBADA")) +
  labs(fill = "From") +
  guides(fill = guide_legend(ncol = 2, override.aes = list(size = 5, col = "black")))

# --- save ---
cat("Saving figure...\n")
ggsave(file.path(OUT_DIR, "Fig_phylogeny_annotation.pdf"),
       p, width = 20, height = 15)

cat("Done.\n")
sessionInfo()
