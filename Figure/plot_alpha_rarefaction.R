#!/usr/bin/env Rscript
# Alpha diversity rarefaction curves (Richness vs sequencing depth)
#
# Two parts:
#   1. Parallel rarefaction calculation (run once, saves result)
#   2. Plot rarefaction curves from precomputed result

# --- auto-detect script directory ---
cmd_args <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", cmd_args, value = TRUE)
script_dir <- if (length(file_arg) > 0) dirname(sub("^--file=", "", file_arg)) else "."

DATA_DIR <- file.path(script_dir, "..", "data")
OUT_DIR  <- script_dir

# --- packages ---
suppressPackageStartupMessages({
  library(tidyverse)
  library(vegan)
  library(parallel)
  library(RColorBrewer)
})

#===============================================================================
# Part 1: Load read count matrix and metadata
#===============================================================================
cat("Loading read count matrix...\n")

# read all files in data directory and merge by bin_name
files <- list.files(DATA_DIR, pattern = "\\.txt$|\\.tsv$", full.names = TRUE)
df <- NULL
for (i in seq_along(files)) {
  df1 <- read.table(files[i], header = TRUE, sep = "\t", check.names = FALSE)
  df <- if (i == 1) df1 else left_join(df, df1, by = "bin_name")
}
rm(df1)

# select sample columns (skip first 4 metadata columns) and build metadata
df_read <- df %>% select(1, 5:28) %>% column_to_rownames(var = "bin_name")
rm(df)

group <- rep(c("24h", "6h"), each = 12)
sample_read <- colnames(df_read)
metadata_read <- data.frame(sample = sample_read, group = group)

cat(sprintf("  %d samples, %d MAGs\n", ncol(df_read), nrow(df_read)))

#===============================================================================
# Part 2: Parallel rarefaction (optional - run once)
#===============================================================================
# Set RUN_RAREFACTION = TRUE to recompute; otherwise skip and load precomputed result.
RUN_RAREFACTION <- FALSE

if (RUN_RAREFACTION) {
  cat("Running parallel rarefaction...\n")

  phyRare <- function(otb, N = 3000) {
    otb1 <- vegan::rrarefy(t(otb), N)
    est <- vegan::estimateR(otb1)
    return(est[1, ])  # Richness
  }

  cl <- makeCluster(12)
  start <- 100
  step <- 3000
  end <- 768073

  clusterExport(cl, varlist = c("phyRare", "df_read"))
  clusterEvalQ(cl, { library(tidyverse); library(vegan) })

  parallel_ps_alpha_rare <- function(chunk) {
    result1 <- NULL
    for (a in 1:10) {
      name <- paste0("depth_", chunk)
      result2 <- phyRare(df_read, chunk) %>%
        as.data.frame() %>%
        setNames(name)
      result1 <- if (is.null(result1)) result2 else cbind(result1, result2)
    }
    return(result1)
  }

  results <- parLapply(cl, seq(start, end, by = step), parallel_ps_alpha_rare)
  result <- do.call(cbind, results)
  stopCluster(cl)

  write.table(result, file.path(DATA_DIR, "alpha_rare.txt"),
              quote = FALSE, sep = "\t", row.names = TRUE, col.names = TRUE)
  cat("  Rarefaction result saved to alpha_rare.txt\n")
}

#===============================================================================
# Part 3: Plot rarefaction curves
#===============================================================================
cat("Plotting rarefaction curves...\n")

alpha2 <- read.table(file.path(DATA_DIR, "alpha_rare.txt"),
                     header = TRUE, row.names = 1, check.names = FALSE)

alpha_rare <- alpha2 %>%
  rownames_to_column(var = "sample") %>%
  pivot_longer(cols = -sample, names_to = "depth", values_to = "value") %>%
  # remove duplicate suffixes (e.g. depth_100.1, depth_100.2) and prefix
  mutate(depth = gsub("\\.[0-9]+$", "", depth),
         depth = gsub("depth_", "", depth),
         depth = as.numeric(depth),
         value = as.numeric(value))

# mean +/- sd per depth per group
result_sum <- alpha_rare %>%
  left_join(metadata_read, by = "sample") %>%
  group_by(depth, group) %>%
  summarise(mean = mean(value), sd = sd(value), .groups = "drop") %>%
  arrange(depth) %>%
  mutate(group = factor(group, levels = c("6h", "24h")))

# select 10 depth points for boxplots
depths_unique <- alpha_rare %>% pull(depth) %>% unique() %>% sort()
box_depths <- depths_unique[c(3, 6, 15, 35, 70, 105, 140, 175, 210, 245)]

alpha_rare_box <- alpha_rare %>%
  filter(depth %in% box_depths) %>%
  left_join(metadata_read, by = "sample")

p_rare <- result_sum %>%
  ggplot(aes(x = factor(depth), y = mean)) +
  geom_line(aes(col = group, group = group), size = 1) +
  geom_errorbar(aes(col = group, ymin = mean - sd, ymax = mean + sd),
                alpha = 0.4, width = 1) +
  geom_boxplot(data = alpha_rare_box,
               aes(x = factor(depth), y = value, fill = group),
               outliers = FALSE, width = 14, linewidth = 0.1) +
  facet_wrap(~ group) +
  scale_x_discrete(
    breaks = c(100, 201100, 402100, 600100, 801100, 1002100),
    labels = c(0, 200000, 400000, 600000, 801100, 1002100),
    expand = expansion(mult = c(0.05, 0.05))
  ) +
  labs(x = "Number of Reads Sampled", y = "Richness") +
  guides(col = "none", fill = "none") +
  scale_color_brewer(palette = "Set2") +
  scale_fill_brewer(palette = "Set2") +
  theme_test() +
  theme(
    axis.title = element_text(size = rel(1.5), face = "bold"),
    axis.text = element_text(size = rel(1), face = "bold", colour = "black"),
    axis.text.x = element_text(angle = 45, hjust = 1),
    strip.background = element_rect(fill = "transparent"),
    strip.text = element_text(size = rel(1.5), face = "bold", colour = "black"),
    strip.placement = "outside"
  )

ggsave(file.path(OUT_DIR, "Fig_alpha_rarefaction.pdf"),
       p_rare, width = 5, height = 3)

cat("Done. Figure saved to", OUT_DIR, "\n")
sessionInfo()
