setwd("/Users/nkui/Library/CloudStorage/OneDrive-InsideMDAnderson/csmGmm/data/")
# Load necessary libraries
library(data.table)
library(dplyr)
library(ggplot2)
library(patchwork)
# 1. Define the pairs we want to merge
runs <- c( "useu", "eujp","usjp")
# Create a list to hold the merged dataframes
merged_list <- list()
for (run in runs) {
  
  message(paste("Merging datasets for:", toupper(run)))
  
  # 2. Define filenames
  meta_file <- paste0("gwas_meta_real2_", run, ".tsv")
  lfdr_file <- paste0("rep_real2lfdr_", run, ".txt")
  
  # 3. Read the data
  df_meta <- fread(meta_file)
  df_lfdr <- fread(lfdr_file)
  
  # 4. Select only the necessary columns
  df_lfdr_clean <- df_lfdr %>% select(chrpos, cumNew)
  
  # 5. Perform the Inner Join
  merged_df <- inner_join(df_meta, df_lfdr_clean, by = "chrpos")
  
  # 6. Save the merged dataset back to the list
  merged_list[[run]] <- merged_df
  
  message(paste(" - Rows in Meta:", nrow(df_meta)))
  message(paste(" - Rows in lfdr:", nrow(df_lfdr)))
  message(paste(" - Rows in Merged:", nrow(merged_df), "\n"))
}
# Define significance thresholds
p_meta_thresh <- 5e-8 
lfdr_thresh <- 0.1
# Initialize a list to hold the generated ggplot objects
plot_list <- list()
title_map <- c("usjp" = "US-JP", "useu" = "US-EU", "eujp" = "EU-JP")

for (run in runs) {
  
  message(paste("\nGenerating Scatter Plot for:", toupper(run)))
  
  df <- merged_list[[run]]
  
  # Clean the data to prevent mathematical errors
  df$p_meta[df$p_meta == 0] <- 1e-10 
  df$cumNew[df$cumNew == 0] <- 1e-10 
  
  # Categorize SNPs
  df <- df %>%
    mutate(
      Category = case_when(
        p_meta < p_meta_thresh & cumNew < lfdr_thresh ~ "Overlap",
        p_meta < p_meta_thresh & cumNew >= lfdr_thresh ~ "Meta",
        p_meta >= p_meta_thresh & cumNew < lfdr_thresh ~ "csmGmm",
        TRUE ~ "Background"
      )
    )
  
  # Make factor levels consistent across plots
  df$Category <- factor(
    df$Category,
    levels = c("Background", "Meta", "csmGmm", "Overlap")
  )
  
  # Arrange for plotting order
  df <- df %>% arrange(Category)
  
  # Build the plot
  p <- ggplot(df, aes(x = -log10(p_meta), y = -log10(cumNew))) +
    geom_point(aes(color = Category), size = 1.5, alpha = 0.7) +
    geom_vline(xintercept = -log10(p_meta_thresh), linetype = "dashed", color = "gray30") +
    geom_hline(yintercept = -log10(lfdr_thresh), linetype = "dashed", color = "gray30") +
    scale_color_manual(
      values = c(
        "Background" = "gray85",
        "Meta" = "#E53935",
        "csmGmm" = "#8E24AA",
        "Overlap" =  "#ffa453"
      ),
      breaks = c("Background", "Meta", "csmGmm", "Overlap"),
      drop = FALSE
    ) +
    guides(
      color = guide_legend(override.aes = list(size = 1.5, alpha = 0.7))
    ) +
    labs(
      title = title_map[[run]],
      x = expression("-log"[10]*"(Meta P-value)"),
      y = expression("-log"[10]*"(lfdr)")
    ) +
    theme_minimal() +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
      legend.title = element_blank(),
      legend.text = element_text(size = 11),
      panel.grid.minor = element_blank(),
      panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5),
      legend.position = if (run == "usjp") "right" else "none" 
    )
  
  plot_list[[run]] <- p
}

# Combine plots


combined_plot <- wrap_plots(plot_list, ncol = 3) +
  plot_annotation(
    theme = theme(plot.title = element_text(size = 18, face = "bold", hjust = 0.5))
  )

# Save final combined plot
ggsave(
  "scatter_plots.png",
  plot = combined_plot,
  width = 16.5,
  height = 5.5,
  dpi = 150,
  bg = "white"
)
message("\nCombined 3-panel scatter plot saved successfully!")