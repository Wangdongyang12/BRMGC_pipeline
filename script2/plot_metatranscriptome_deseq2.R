#!/usr/bin/env Rscript
# Metatranscriptome differential expression: DESeq2 (6h vs 24h, paired design)
# Outputs: volcano plot and phylum-level scatter plot

# --- auto-detect script directory ---
cmd_args <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", cmd_args, value = TRUE)
script_dir <- if (length(file_arg) > 0) dirname(sub("^--file=", "", file_arg)) else "."

DATA_DIR <- file.path(script_dir, "..", "data")
OUT_DIR  <- script_dir

# --- packages ---
suppressPackageStartupMessages({
  library(tidyverse)
  library(DESeq2)
  library(cowplot)
  library(RColorBrewer)
})

#===============================================================================
# Load data and metadata
#===============================================================================
cat("Loading metatranscriptome data...\n")

metatran_tpm <- read.table(file.path(DATA_DIR, "metatran_tpm.txt"),
                            header = TRUE, row.names = 1, check.names = FALSE)
read <- read.table(file.path(DATA_DIR, "metatran_read.txt"),
                   header = TRUE, row.names = 1, check.names = FALSE)

# sample metadata:24h (12), 6h (12)

# self-binned MAG list (intersect with expressed genes)
self <- read.table(file.path(DATA_DIR, "self_3834.txt"), header = FALSE) %>%
  setNames("bin_name")
read3 <- read2 %>% rownames_to_column(var = "bin_name") %>% select(bin_name)
self3736 <- inner_join(self, read3, by = "bin_name") %>% pull(bin_name)

cat(sprintf("  %d genes, %d samples (6h vs 24h)\n", nrow(read2), ncol(read2)))
cat(sprintf("  %d self-binned genes expressed\n", length(self3736)))

#===============================================================================
# DESeq2 (paired design: ~pair + group)
#===============================================================================
cat("Running DESeq2...\n")

deseq2.obj <- DESeqDataSetFromMatrix(countData = read2,
                                       colData = metadata2,
                                       design = ~pair + group)
deseq2_2.obj <- DESeq(deseq2.obj)

contrast <- c("group", "24h", "6h")
res <- results(deseq2_2.obj, contrast = contrast)

# add normalized mean counts per group
group_6h  <- rowMeans(counts(deseq2_2.obj, normalized = TRUE)[, colData(deseq2_2.obj)$group == "6h"])
group_24h <- rowMeans(counts(deseq2_2.obj, normalized = TRUE)[, colData(deseq2_2.obj)$group == "24h"])
res <- cbind(group_6h, group_24h, as.data.frame(res))

# classify direction and self-binned status
result <- res %>%
  rownames_to_column(var = "name") %>%
  mutate(direction = case_when(
    padj > 0.05 | abs(log2FoldChange) < 1 ~ "Non_significant",
    log2FoldChange >= 1 ~ "Up_regulated",
    TRUE ~ "Down_regulated"
  )) %>%
  mutate(selected = if_else(padj <= 0.05 & abs(log2FoldChange) >= 1 & name %in% self3736,
                             "Yes", "No")) %>%
  mutate(direction = factor(direction, levels = c("Up_regulated", "Non_significant", "Down_regulated")))

cat(sprintf("  Up: %d | Down: %d | Non-significant: %d\n",
            sum(result$direction == "Up_regulated"),
            sum(result$direction == "Down_regulated"),
            sum(result$direction == "Non_significant")))

#===============================================================================
# Fig 1: Volcano plot
#===============================================================================
cat("Plotting volcano plot...\n")

p_volcano <- result %>%
  ggplot(aes(x = log2FoldChange, y = -log10(padj))) +
  geom_point(size = 2, aes(color = direction), show.legend = FALSE) +
  geom_hline(yintercept = -log10(0.05), linetype = "dotdash", color = "grey30") +
  geom_vline(xintercept = c(-1, 1), linetype = "dotdash", color = "grey30") +
  scale_color_manual(values = c("#FF0102", "#a9a9a9", "#1500FF")) +
  labs(x = "Log2(FC)", y = expression(-Log[10](P_value))) +
  theme_half_open() +
  ylim(0, 100)

ggsave(file.path(OUT_DIR, "Fig1_volcano.pdf"),
       p_volcano, width = 7, height = 5)

#===============================================================================
# Fig 2: Phylum-level scatter plot
#===============================================================================
cat("Plotting phylum-level scatter plot...\n")

tax <- read.table(file.path(DATA_DIR, "sum_tax_7_14941.tsv"),
                  header = TRUE, sep = "\t", check.names = FALSE)

result2 <- result %>%
  mutate(name = gsub("-", "_", name)) %>%
  left_join(tax, by = c("name" = "bin_name"))

# merge all Bacillota sub-phyla
result2$Phylum <- result2$Phylum %>%
  gsub("Bacillota_.*", "Bacillota_ALL", .) %>%
  gsub("Bacillota$", "Bacillota_ALL", .)

# top 10 phyla + Other
p_name10 <- result2 %>% pull(Phylum) %>% table() %>%
  sort(decreasing = TRUE) %>% names() %>% .[1:10]
p_name_other <- c(p_name10, "Other")

result2 <- result2 %>%
  mutate(Phylum = if_else(Phylum %in% p_name10, Phylum, "Other")) %>%
  mutate(Phylum = factor(Phylum, levels = p_name_other))

# arrange by phylum, assign numeric x position
result3 <- result2 %>%
  arrange(Phylum) %>%
  rownames_to_column(var = "num") %>%
  mutate(num = as.numeric(num),
         size = abs(log2FoldChange))

# custom colors (Set2 + Set3, remove duplicates)
color1 <- c(brewer.pal(8, "Set2"), brewer.pal(10, "Set3")) %>%
  unique() %>% .[-c(8, 10, 11)]

# x-axis break positions at phylum boundaries
phylum_breaks <- result3 %>%
  group_by(Phylum) %>%
  summarise(mid = median(num), .groups = "drop") %>%
  pull(mid)

p_phylum <- result3 %>%
  ggplot(aes(x = num, y = -log10(padj))) +
  geom_point(data = . %>% filter(direction == "Non_significant"),
             color = "grey70", size = 1) +
  geom_point(data = . %>% filter(direction != "Non_significant"),
             aes(color = Phylum, shape = direction, size = size)) +
  scale_color_manual(values = color1) +
  scale_shape_manual(values = c(17, 6, 6)) +
  scale_size_continuous(range = c(1, 4)) +
  scale_y_continuous(expand = expansion(mult = c(0, 0)), limits = c(0, 100)) +
  scale_x_continuous(breaks = phylum_breaks, labels = p_name_other) +
  geom_hline(yintercept = -log10(0.05), linetype = "dotted", color = "darkred") +
  labs(x = "Phylum", y = expression(-Log[10](P_value)),
       size = expression(Log[2](FC)), shape = "Label") +
  theme_test() +
  theme(
    axis.title = element_text(size = rel(1.5), face = "bold"),
    axis.text = element_text(size = rel(1), face = "bold", colour = "black"),
    axis.text.x = element_text(angle = 45, hjust = 1),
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
  ) +
  guides(col = "none",
         shape = guide_legend(ncol = 2, override.aes = list(size = 4)),
         size = guide_legend(ncol = 3))

ggsave(file.path(OUT_DIR, "Fig2_phylum_scatter.pdf"),
       p_phylum, width = 14, height = 7)

cat("Done. Figures saved to", OUT_DIR, "\n")
sessionInfo()
