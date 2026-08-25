#!/usr/bin/env Rscript
# Alpha diversity analysis: 8 indices compared between groups (6h vs 24h)
#
# Required input variables (load before running):
#   df_tpm        : TPM matrix, first column = bin_name
#   df_read       : read count matrix, first column = bin_name
#   metadata_tpm  : sample metadata for TPM, columns = sample, group
#   metadata_read : sample metadata for reads, columns = sample, group

# --- auto-detect script directory ---
cmd_args <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", cmd_args, value = TRUE)
script_dir <- if (length(file_arg) > 0) dirname(sub("^--file=", "", file_arg)) else "."

OUT_DIR <- script_dir

# --- packages ---
suppressPackageStartupMessages({
  library(tidyverse)
  library(vegan)
  library(ggpubr)
  library(gghalves)
  library(RColorBrewer)
})

#===============================================================================
# Alpha diversity calculation
#===============================================================================
cat("Calculating alpha diversity indices...\n")

# diversity indices from TPM
pro2 <- df_tpm %>% column_to_rownames(var = "bin_name")
x_tpm <- t(pro2)

Shannon         <- vegan::diversity(x_tpm)
Inv_Simpson     <- vegan::diversity(x_tpm, index = "invsimpson")
Simpson         <- vegan::diversity(x_tpm, index = "simpson")
S_tpm           <- vegan::specnumber(x_tpm)
Pielou_evenness <- Shannon / log(S_tpm)
Simpson_evenness <- Inv_Simpson / S_tpm

# richness estimators from read counts
read2 <- df_read %>% column_to_rownames(var = "bin_name")
x_read <- t(read2)
est <- vegan::estimateR(x_read)

Richness <- est[1, ]
Chao1    <- est[2, ]
ACE      <- est[4, ]

# combine into one data frame
alpha <- data.frame(
  Shannon = Shannon,
  Simpson = Simpson,
  Inv_Simpson = Inv_Simpson,
  Pielou_evenness = Pielou_evenness,
  Simpson_evenness = Simpson_evenness,
  Richness = Richness,
  Chao1 = Chao1,
  ACE = ACE
)

#===============================================================================
# Plotting function
#===============================================================================

#' Plot one alpha diversity index: half-violin + half-point + boxplot
#' @param vec named numeric vector of the index
#' @param metadata metadata data frame (sample, group)
#' @param index_name character, used as x-axis label and output filename
#' @param y_lim numeric vector of length 2, y-axis limits
#' @param signif_y numeric, y position for significance bracket
#' @param signif_col character, color for significance bracket
#' @param signif_size numeric, text size for significance label
plot_alpha <- function(vec, metadata, index_name,
                       y_lim = NULL, signif_y = NULL,
                       signif_col = "red", signif_size = 8) {
  comp_list <- list(c("6h", "24h"))

  df <- vec %>%
    as.data.frame() %>%
    setNames(index_name) %>%
    rownames_to_column(var = "name") %>%
    left_join(metadata, by = c("name" = "sample")) %>%
    mutate(group = factor(group, levels = c("6h", "24h")))

  # Wilcoxon test (printed to console)
  test_res <- compare_means(as.formula(paste(index_name, "~ group")),
                             df, method = "wilcox.test")
  cat(sprintf("  %s: p = %s\n", index_name,
              ifelse(is.na(test_res$p), "NA", signif(test_res$p, 4))))

  p <- df %>%
    ggplot(aes(x = group, y = .data[[index_name]])) +
    geom_half_violin(aes(fill = group), side = "l",
                     position = position_nudge(x = -0.1),
                     trim = FALSE, color = NA, alpha = 0.5, adjust = 1.2) +
    geom_half_point(aes(fill = group, col = group),
                    position = position_nudge(x = 0.1),
                    size = 3, shape = 21, range_scale = 0.5, alpha = 0.5) +
    geom_boxplot(aes(col = group, fill = group), width = 0.1, alpha = 0.5) +
    labs(x = index_name) +
    guides(fill = "none", col = "none") +
    scale_fill_brewer(palette = "Set2") +
    scale_color_brewer(palette = "Set2") +
    theme_test() +
    theme(
      axis.title.y = element_blank(),
      axis.title = element_text(size = rel(1.5), face = "bold"),
      axis.text = element_text(size = rel(1), face = "bold", colour = "black")
    )

  if (!is.null(signif_y)) {
    p <- p + geom_signif(comparisons = comp_list, test = "wilcox.test",
                          map_signif_level = TRUE, y_position = signif_y,
                          col = signif_col, textsize = signif_size, alpha = 0.4)
  }
  if (!is.null(y_lim)) {
    p <- p + ylim(y_lim[1], y_lim[2])
  }

  ggsave(file.path(OUT_DIR, paste0("Fig_", index_name, ".pdf")),
         p, width = 2.86, height = 4.05)
  invisible(p)
}

#===============================================================================
# Generate all 8 plots
#===============================================================================
cat("Generating alpha diversity plots...\n")

# TPM-based indices (metadata_tpm)
plot_alpha(Shannon, metadata_tpm, "Shannon",
           y_lim = c(7.5, 8.3), signif_y = 8.25)

plot_alpha(Simpson, metadata_tpm, "Simpson",
           y_lim = c(0.9974, 1), signif_y = 0.99962)

plot_alpha(Inv_Simpson, metadata_tpm, "Inv_Simpson",
           y_lim = c(200, 1400), signif_y = 1300)

plot_alpha(Pielou_evenness, metadata_tpm, "Pielou_evenness",
           y_lim = c(0.78, 0.87), signif_y = 0.86,
           signif_col = "grey50", signif_size = 5)

plot_alpha(Simpson_evenness, metadata_tpm, "Simpson_evenness",
           y_lim = c(0.01, 0.1), signif_y = 0.09)

# read-based richness estimators (metadata_read)
plot_alpha(Richness, metadata_read, "Richness",
           y_lim = c(13800, 14700), signif_y = 14600)

plot_alpha(Chao1, metadata_read, "Chao1",
           y_lim = c(14000, 14750), signif_y = 14650)

plot_alpha(ACE, metadata_read, "ACE",
           y_lim = c(14000, 14750), signif_y = 14650)

cat("Done. Figures saved to", OUT_DIR, "\n")
sessionInfo()
